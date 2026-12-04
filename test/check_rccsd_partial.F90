module check_rccsd_partial_suite
   !!
   !! The PARTIAL SUMS of the closed-shell RI-CCSD intermediates and T1 terms that a run over ranks adds with an allreduce
   !! (src/post_hf/ccsd/trc_rccsd_update.F90, PARTIAL SUMS): each rank sums over its own virtuals d, the two blocks of the
   !! layout (trc_rccsd_layout) alone, and the ranks' sums are the whole. Run here with every rank one after the other in
   !! ONE process, for rank counts 1, 2, 3, 5 and 12 (v = 19 virtuals: with 12 ranks 5 of the 24 blocks are EMPTY), on
   !! water cc-pVDZ with cc-pVDZ-RIFIT (frozen core 1, o = 4, v = 19) and random amplitudes:
   !!   1 Foo, Fvv, Fov (`rccsd_inter_part`) against the whole `rccsd_inter_one_particle`'s, to 1e-13; one rank, whose slab is
   !!     every virtual, BITWISE the same; the energy's partials per (j,b) are disjoint, so their sum is bitwise the
   !!     whole array and the energy from it the whole energy
   !!   2 the tau term of Woooo (`rccsd_w_woooo`, `rccsd_w_woooo_part`), the first rank on its base and the others from zero,
   !!     against the one-rank Woooo
   !!   3 the Y of the ladder's t1 t1 correction (`rccsd_ladder_y_part`) against a host loop of its definition
   !!   4 the two tau terms of the T1 equation (`rccsd_update_t1_partial`, with the lam term cut by a, the (kd|ac) term by d)
   !!     against a host loop of their definition, through the factors, so independent of the GEMMs
   !!   5 the slab: its columns, the runs the GEMMs take, and the scratch of a follower, which holds its columns alone
   !!
   use pic_types, only: dp, int64
   use pic_strings, only: to_string
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use trc_api, only: trc_basis_t, trc_pairlist_t, trc_bind_device
   use trc_scf_driver, only: trc_scf_result_t
   use trc_linalg, only: trc_linalg_t
   use trc_device_memory, only: device_memory_set_cap
   use trc_rccsd_ints, only: trc_rccsd_ints_t, trc_rccsd_ints_options_t
   use trc_rccsd_inter, only: trc_rccsd_amps_t, trc_rccsd_inter_t, trc_rccsd_scratch_t, rccsd_inter_build_tau, &
                              rccsd_inter_one_particle, rccsd_inter_part, rccsd_inter_energy_part, rccsd_inter_energy_sum, &
                              rccsd_inter_part_flops
   use trc_rccsd_w, only: trc_rccsd_w_t, trc_rccsd_wscratch_t, rccsd_w_woooo, rccsd_w_woooo_part
   use trc_rccsd_ladder, only: trc_rccsd_ladder_t, trc_rccsd_lscratch_t, trc_rccsd_ladder_options_t, RCCSD_LADDER_HALF, &
                               rccsd_ladder_y_part
   use trc_rccsd_layout, only: trc_rccsd_layout_t, trc_rccsd_dslab_t, rccsd_layout_dslab_full, trc_rccsd_split_t
   use trc_rccsd_update, only: trc_rccsd_update_t, rccsd_update_t1_partial
   use rccsd_test_support, only: MOL_NFROZEN, load_molecule, run_scf
   implicit none
   private
   public :: collect_check_rccsd_partial

   integer, parameter :: WATER = 1
   integer, parameter :: KS(5) = [1, 2, 3, 5, 12]
   real(dp), parameter :: TOL = 1.0e-13_dp
   logical :: computed = .false.
   type(trc_basis_t) :: bas, aux
   type(trc_pairlist_t) :: pl
   type(trc_scf_result_t) :: res
   type(trc_linalg_t) :: la
   integer :: nocc = 0

contains

   subroutine collect_check_rccsd_partial(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("slab: columns, runs, empty blocks", test_slab), &
                  new_unittest("Foo, Fvv, Fov and the energy partials sum to the whole", test_inter_partials), &
                  new_unittest("tau and the energy of a slab read only its own columns of t2", test_own_t2), &
                  new_unittest("Woooo's tau term sums to the whole", test_woooo_partials), &
                  new_unittest("the ladder's Y sums to its definition", test_y_partials), &
                  new_unittest("the T1 tau terms sum to their definition", test_t1_partials), &
                  new_unittest("a follower's scratch holds its columns alone", test_lean_scratch), &
                  new_unittest("lov of a slab reads only the slab's last-index columns of ovov", test_lov_own_slab) &
                  ]
   end subroutine collect_check_rccsd_partial

   subroutine ensure_computed()
      integer, allocatable :: zint(:)
      integer :: dev
      logical :: supported

      if (computed) return
      dev = trc_bind_device(0)
      call load_molecule(WATER, bas, aux, pl, zint, nocc, supported)
      if (.not. supported) then
         print "(a)", "SKIP check_rccsd_partial: this build's density-fitting kernels stop below the cc-pVDZ-RIFIT shells"
         stop 0
      end if
      call run_scf(bas, nocc, res)
      call la%init(2)
      computed = .true.
   end subroutine ensure_computed

   subroutine build_ints(ints, amps)
      type(trc_rccsd_ints_t), intent(out) :: ints
      type(trc_rccsd_amps_t), intent(out) :: amps

      type(trc_rccsd_ints_options_t) :: bopts

      bopts%nalpha = nocc
      bopts%nbeta = nocc
      bopts%nfrozen = MOL_NFROZEN(WATER)
      call device_memory_set_cap(0_int64)
      call ints%build(bas, aux, pl, res%cmo(:, :, 1), res%eps(:, 1), la, bopts)
      call amps%init(ints%no, ints%nv)
      call random_number(amps%t1)
      call random_number(amps%t2)
      amps%t1 = 0.2_dp*(amps%t1 - 0.5_dp)
      amps%t2 = 0.1_dp*(amps%t2 - 0.5_dp)
      call amps%push()
   end subroutine build_ints

   function relerr(a, b) result(e)
      !! max |a - b| over max(1, max |b|)
      real(dp), intent(in) :: a(:), b(:)
      real(dp) :: e

      e = maxval(abs(a - b))/max(1.0_dp, maxval(abs(b)))
   end function relerr

   subroutine test_slab(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_layout_t) :: lay
      type(trc_rccsd_dslab_t) :: s
      integer :: k, r, c, d, n, first(2), count(2), col0(2), total
      logical :: ok, seen(19)

      call lay%init(4, 19, 12, ok)
      call check(error, ok, "layout of 19 virtuals over 12 ranks")
      if (allocated(error)) return
      seen = .false.
      total = 0
      do r = 0, 11
         s = lay%dslab(r)
         call check(error, s%ncol == lay%nb(r), "ncol is the width of the slab")
         if (allocated(error)) return
         do c = 1, s%ncol
            d = s%global(c)
            call check(error, d >= 1 .and. d <= 19 .and. s%local(d) == c .and. lay%owner(d) == r, "column <-> virtual")
            if (allocated(error)) return
            call check(error, .not. seen(d), "a virtual is in one slab only")
            if (allocated(error)) return
            seen(d) = .true.
         end do
         call check(error, s%global(0) == 0 .and. s%global(s%ncol + 1) == 0, "outside the slab")
         if (allocated(error)) return
         call s%merged(n, first, count, col0)
         call check(error, sum(count(1:n)) == s%ncol, "the runs hold every column")
         if (allocated(error)) return
         do k = 1, n
            call check(error, s%local(first(k)) == col0(k) + 1 .and. count(k) > 0, "a run starts at its first column")
            if (allocated(error)) return
         end do
         total = total + s%ncol
      end do
      call check(error, total == 19 .and. all(seen), "the slabs cover the virtuals once")
      if (allocated(error)) return
      ! one rank: the two blocks are ONE run (the single GEMM an unsplit run makes); the last rank's two middle blocks too
      call lay%init(4, 19, 1, ok)
      s = lay%dslab(0)
      call s%merged(n, first, count, col0)
      call check(error, n == 1 .and. first(1) == 1 .and. count(1) == 19, "one rank: one run over every virtual")
      if (allocated(error)) return
      call lay%init(4, 19, 3, ok)
      s = lay%dslab(2)
      call s%merged(n, first, count, col0)
      call check(error, n == 1 .and. count(1) == s%ncol, "the last of three ranks owns two neighbouring blocks: one run")
      if (allocated(error)) return
      s = lay%dslab(0)
      call s%merged(n, first, count, col0)
      call check(error, n == 2, "the first of three ranks owns two separate blocks")
      s = rccsd_layout_dslab_full(19)
      call check(error, s%ncol == 19 .and. s%global(19) == 19 .and. s%local(7) == 7, "the full slab")
   end subroutine test_slab

   subroutine test_inter_partials(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_ints_t) :: ints
      type(trc_rccsd_amps_t) :: amps
      type(trc_rccsd_inter_t) :: ref, part
      type(trc_rccsd_scratch_t) :: sref, spart
      type(trc_rccsd_layout_t) :: lay
      real(dp), allocatable :: foo(:), fvv(:), fov(:), ps(:), pd(:)
      real(dp) :: es0, ed0, es, ed
      integer :: ik, k, r, no, nv
      logical :: ok

      call ensure_computed()
      call build_ints(ints, amps)
      no = ints%no
      nv = ints%nv
      call ref%init(no, nv)
      call sref%init(ints)
      call rccsd_inter_one_particle(ints, amps, ref, sref, la)
      call check(error, .not. sref%status%has_error(), "the whole intermediates")
      if (allocated(error)) return
      call ref%pull()
      call rccsd_inter_energy_part(amps, sref)
      call rccsd_inter_energy_sum(sref, es0, ed0)
      do ik = 1, size(KS)
         k = KS(ik)
         call lay%init(no, nv, k, ok)
         allocate (foo(no*no), fvv(nv*nv), fov(no*nv), ps(no*nv), pd(no*nv))
         foo = 0.0_dp
         fvv = 0.0_dp
         fov = 0.0_dp
         ps = 0.0_dp
         pd = 0.0_dp
         do r = 0, k - 1
            call part%init(no, nv)
            call spart%init(ints, slab=lay%dslab(r), lean=r > 0)
            call check(error, .not. spart%status%has_error(), "scratch of rank "//to_string(r)//" of "//to_string(k))
            if (allocated(error)) return
            call rccsd_inter_build_tau(ints, amps, part, spart)
            call rccsd_inter_part(ints, amps, part, spart, la)
            call check(error, .not. spart%status%has_error(), "partials of rank "//to_string(r)//": "// &
                       spart%status%get_message())
            if (allocated(error)) return
            call part%pull()
            foo = foo + reshape(part%foo, [no*no])
            fvv = fvv + reshape(part%fvv, [nv*nv])
            fov = fov + reshape(part%fov, [no*nv])
            call rccsd_inter_energy_part(amps, spart)
            ps = ps + spart%part_s
            pd = pd + spart%part_d
            call spart%release()
            call part%release()
         end do
         if (k == 1) then
            call check(error, all(foo == reshape(ref%foo, [no*no])) .and. all(fvv == reshape(ref%fvv, [nv*nv])) .and. &
                       all(fov == reshape(ref%fov, [no*nv])), "one rank: Foo, Fvv, Fov bitwise the whole ones")
         else
            call check(error, relerr(foo, reshape(ref%foo, [no*no])) < TOL, "Foo over "//to_string(k)//" ranks: "// &
                       to_string(relerr(foo, reshape(ref%foo, [no*no])), "es9.2"))
            if (allocated(error)) return
            call check(error, relerr(fvv, reshape(ref%fvv, [nv*nv])) < TOL, "Fvv over "//to_string(k)//" ranks: "// &
                       to_string(relerr(fvv, reshape(ref%fvv, [nv*nv])), "es9.2"))
            if (allocated(error)) return
            call check(error, relerr(fov, reshape(ref%fov, [no*nv])) < TOL, "Fov over "//to_string(k)//" ranks: "// &
                       to_string(relerr(fov, reshape(ref%fov, [no*nv])), "es9.2"))
         end if
         if (allocated(error)) return
         ! the energy: disjoint partials, so the sum is the whole array and the energy the whole energy, bit for bit
         call check(error, all(ps == sref%part_s) .and. all(pd == sref%part_d), "the energy's partials over "//to_string(k)// &
                    " ranks are the whole array, bitwise")
         if (allocated(error)) return
         spart%no = no
         spart%nv = nv
         allocate (spart%part_s(no*nv), spart%part_d(no*nv))
         spart%part_s = ps
         spart%part_d = pd
         call rccsd_inter_energy_sum(spart, es, ed)
         deallocate (spart%part_s, spart%part_d)
         call check(error, es == es0 .and. ed == ed0, "the energy from the summed partials is the whole energy, bitwise")
         if (allocated(error)) return
         deallocate (foo, fvv, fov, ps, pd)
      end do
      call check(error, rccsd_inter_part_flops(no, nv, nv) > 0 .and. rccsd_inter_part_flops(no, nv, 0) == 0, "the flops")
      call sref%release()
      call ref%release()
      call amps%release()
      call ints%release()
   end subroutine test_inter_partials

   subroutine test_own_t2(error)
      !! The slab route's readers of a rank's own columns of t2 read `t2own` and nothing of the whole array: tau of the slab
      !! (`rccsd_inter_build_tau` with an own tau) and the energy's partials, with the whole device t2 poisoned in every column
      !! after `t2own` is filled, equal the whole ones bitwise
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_ints_t) :: ints
      type(trc_rccsd_amps_t) :: amps
      type(trc_rccsd_inter_t) :: ref, part
      type(trc_rccsd_scratch_t) :: sref, spart
      type(trc_rccsd_layout_t) :: lay
      type(trc_rccsd_dslab_t) :: sl
      real(dp), allocatable :: ps(:), pd(:), t20(:, :, :, :)
      integer :: ik, k, r, bl, no, nv, nzero
      integer, allocatable :: ranks(:)
      logical :: ok, same_tau

      call ensure_computed()
      call build_ints(ints, amps)
      no = ints%no
      nv = ints%nv
      call ref%init(no, nv)
      call sref%init(ints)
      call rccsd_inter_build_tau(ints, amps, ref, sref)
      call check(error, .not. sref%status%has_error(), "the whole tau")
      if (allocated(error)) return
      call ref%pull()
      call rccsd_inter_energy_part(amps, sref)
      t20 = amps%t2
      allocate (ps(no*nv), pd(no*nv))
      ! more ranks than 2 v leave ranks with NO columns: their zero-size t2own, tau and lov go through every kernel (the only
      ! configuration in which an assumed-size dummy's one-column implicit data range runs past the allocation on a device)
      ranks = [KS, 2*nv + 3]
      nzero = 0
      same_tau = .true.
      do ik = 1, size(ranks)
         k = ranks(ik)
         call lay%init(no, nv, k, ok)
         ps = 0.0_dp
         pd = 0.0_dp
         do r = 0, k - 1
            sl = lay%dslab(r)
            if (sl%ncol == 0) nzero = nzero + 1
            call part%init(no, nv, ncols=sl%ncol)
            call spart%init(ints, slab=sl, lean=r > 0)
            call amps%own_init(sl%ncol, ok)
            call amps%own_from_host(sl)
            amps%t2 = 1.0e30_dp
            !$acc update device(amps%t2)
            call rccsd_inter_build_tau(ints, amps, part, spart)
            call rccsd_inter_energy_part(amps, spart)
            amps%t2 = t20
            !$acc update device(amps%t2)
            call amps%own_free()
            call check(error, .not. spart%status%has_error(), "own tau and energy of rank "//to_string(r)//" of "//to_string(k))
            if (allocated(error)) return
            call part%pull()
            do bl = 1, sl%ncol
               same_tau = same_tau .and. all(part%tau(:, :, :, bl) == ref%tau(:, :, :, sl%global(bl)))
            end do
            ps = ps + spart%part_s
            pd = pd + spart%part_d
            call spart%release()
            call part%release()
         end do
         call check(error, same_tau, "tau of the own columns equals the whole tau's columns, bitwise, over "//to_string(k)//" ranks")
         if (allocated(error)) return
         call check(error, all(ps == sref%part_s) .and. all(pd == sref%part_d), "the energy's partials from the own columns "// &
                    "over "//to_string(k)//" ranks are the whole array, bitwise")
         if (allocated(error)) return
      end do
      call sref%release()
      call ref%release()
      call amps%release()
      call ints%release()
      call check(error, nzero > 0, "ranks without columns were run through the own-column kernels")
      if (allocated(error)) return
   end subroutine test_own_t2

   subroutine test_woooo_partials(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_ints_t) :: ints
      type(trc_rccsd_amps_t) :: amps
      type(trc_rccsd_inter_t) :: inter
      type(trc_rccsd_scratch_t) :: scr
      type(trc_rccsd_w_t) :: wref, w0
      type(trc_rccsd_wscratch_t) :: wsref, ws0
      type(trc_rccsd_layout_t) :: lay
      real(dp), allocatable :: total(:), buf(:)
      integer :: ik, k, r, no, nv, no4
      logical :: ok, pass

      call ensure_computed()
      call build_ints(ints, amps)
      no = ints%no
      nv = ints%nv
      no4 = no**4
      call inter%init(no, nv)
      call scr%init(ints, tau_only=.true.)
      call rccsd_inter_build_tau(ints, amps, inter, scr)
      call wref%init(no, nv)
      call wsref%init(ints)
      call rccsd_w_woooo(ints, amps, inter, wref, wsref, la)
      call check(error, .not. wsref%status%has_error(), "the whole Woooo")
      if (allocated(error)) return
      call wref%pull()
      allocate (total(no4), buf(no4))
      !$acc enter data create(buf)
      pass = .true.
      do ik = 1, size(KS)
         k = KS(ik)
         call lay%init(no, nv, k, ok)
         ! the first rank: the base and its own partial; the others from zero
         call w0%init(no, nv)
         call ws0%init(ints)
         call rccsd_w_woooo(ints, amps, inter, w0, ws0, la, lay%dslab(0))
         pass = .not. ws0%status%has_error()
         if (.not. pass) exit
         call w0%pull()
         total = reshape(w0%woooo, [no4])
         do r = 1, k - 1
            call scr%release()
            call scr%init(ints, slab=lay%dslab(r), lean=.true.)
            call rccsd_w_woooo_part(ints, inter%tau, lay%dslab(r), scr%pack1, buf, 0.0_dp, la)
            !$acc update self(buf)
            total = total + buf
         end do
         if (k == 1) then
            pass = all(total == reshape(wref%woooo, [no4]))
         else
            pass = relerr(total, reshape(wref%woooo, [no4])) < TOL
         end if
         call ws0%release()
         call w0%release()
         if (.not. pass) exit
      end do
      !$acc exit data delete(buf)
      call check(error, pass, "Woooo over "//to_string(k)//" ranks (one rank: bitwise): "// &
                 to_string(relerr(total, reshape(wref%woooo, [no4])), "es9.2"))
      deallocate (total, buf)
      call ws0%release()
      call w0%release()
      call scr%release()
      call wsref%release()
      call wref%release()
      call inter%release()
      call amps%release()
      call ints%release()
   end subroutine test_woooo_partials

   subroutine test_y_partials(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_ints_t) :: ints
      type(trc_rccsd_amps_t) :: amps
      type(trc_rccsd_inter_t) :: inter
      type(trc_rccsd_scratch_t) :: scr
      type(trc_rccsd_ladder_t) :: lad
      type(trc_rccsd_lscratch_t) :: ls
      type(trc_rccsd_ladder_options_t) :: lopts
      type(trc_rccsd_layout_t) :: lay
      real(dp), allocatable :: y(:), yref(:)
      integer :: ik, k, r, no, nv, i, j, kk, l, c, d
      logical :: ok

      call ensure_computed()
      call build_ints(ints, amps)
      no = ints%no
      nv = ints%nv
      call inter%init(no, nv)
      call scr%init(ints, tau_only=.true.)
      call rccsd_inter_build_tau(ints, amps, inter, scr)
      call inter%pull()
      lopts%form = RCCSD_LADDER_HALF
      call lad%init(no, nv)
      call ls%init(ints, lopts)
      call check(error, .not. ls%status%has_error(), "the ladder scratch")
      if (allocated(error)) return
      ! Y(i,j,k,l) = sum_cd tau(i,j,c,d) ovov(k,c,l,d), from the definition, on the host
      allocate (yref(no**4), y(no**4))
      yref = 0.0_dp
      do l = 1, no
         do kk = 1, no
            do j = 1, no
               do i = 1, no
                  do d = 1, nv
                     do c = 1, nv
                        yref(i + no*(j - 1 + no*(kk - 1 + no*(l - 1)))) = yref(i + no*(j - 1 + no*(kk - 1 + no*(l - 1)))) + &
                                                                          inter%tau(i, j, c, d)*ints%ovov(kk, c, l, d)
                     end do
                  end do
               end do
            end do
         end do
      end do
      do ik = 1, size(KS)
         k = KS(ik)
         call lay%init(no, nv, k, ok)
         y = 0.0_dp
         do r = 0, k - 1
            call rccsd_ladder_y_part(ints, inter, lad, ls, la, lay%dslab(r))
            call check(error, .not. ls%status%has_error(), "Y of rank "//to_string(r)//" of "//to_string(k)//": "// &
                       ls%status%get_message())
            if (allocated(error)) return
            !$acc update self(ls%ymat)
            y = y + ls%ymat
         end do
         call check(error, relerr(y, yref) < TOL, "Y over "//to_string(k)//" ranks: "//to_string(relerr(y, yref), "es9.2"))
         if (allocated(error)) return
      end do
      call ls%release()
      call lad%release()
      call scr%release()
      call inter%release()
      call amps%release()
      call ints%release()
   end subroutine test_y_partials

   subroutine test_t1_partials(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_ints_t) :: ints
      type(trc_rccsd_amps_t) :: amps
      type(trc_rccsd_update_t) :: upd
      type(trc_rccsd_ladder_options_t) :: lopts
      real(dp), allocatable :: t1ref(:), t1sum(:), t1new(:), kdac(:, :, :, :)
      real(dp) :: lam
      integer :: ik, k, r, no, nv, naux, i, a, kk, l, c, d, p
      logical :: pass, own_ok

      call ensure_computed()
      call build_ints(ints, amps)
      no = ints%no
      nv = ints%nv
      naux = ints%naux
      own_ok = .true.
      ! the reference, from the definitions: (kd|ac) = sum_P b_ov(kd,P) b_vv(ac,P), y(i,c,k,d) = 2 tau(i,k,c,d) - tau(i,k,d,c),
      ! lam(k,i,l,c) = 2 ooov(k,i,l,c) - ooov(l,i,k,c), tau = t2 + t1 t1
      allocate (kdac(no, nv, nv, nv), t1ref(no*nv))
      do c = 1, nv
         do a = 1, nv
            do d = 1, nv
               do kk = 1, no
                  kdac(kk, d, a, c) = dot_product(ints%b_ov(kk + no*(d - 1), :), ints%b_vv(a + nv*(c - 1), :))
               end do
            end do
         end do
      end do
      t1ref = 0.0_dp
      do a = 1, nv
         do i = 1, no
            do d = 1, nv
               do c = 1, nv
                  do kk = 1, no
                     t1ref(i + no*(a - 1)) = t1ref(i + no*(a - 1)) + kdac(kk, d, a, c)* &
                                             (2.0_dp*tau(i, kk, c, d) - tau(i, kk, d, c))
                  end do
               end do
            end do
            do c = 1, nv
               do l = 1, no
                  do kk = 1, no
                     lam = 2.0_dp*ints%ooov(kk, i, l, c) - ints%ooov(l, i, kk, c)
                     t1ref(i + no*(a - 1)) = t1ref(i + no*(a - 1)) - lam*tau(kk, l, a, c)
                  end do
               end do
            end do
         end do
      end do
      lopts%form = RCCSD_LADDER_HALF
      allocate (t1sum(no*nv), t1new(no*nv))
      !$acc enter data create(t1new)
      pass = .true.
      do ik = 1, 2*size(KS)
         ! the second half of the rank counts again with every follower array of its own (no lending: `lend` false)
         k = KS(mod(ik - 1, size(KS)) + 1)
         t1sum = 0.0_dp
         do r = 0, k - 1
            call upd%init(ints, lopts, follower=r > 0, split=trc_rccsd_split_t(k, r), lend=ik <= size(KS))
            if (ik > size(KS) .and. r > 0) then
               if (any(upd%donor /= 0) .or. .not. allocated(upd%scr%pack1) .or. .not. allocated(upd%scr%lq) .or. &
                   .not. allocated(upd%scr%n1p) .or. .not. allocated(upd%lamp)) own_ok = .false.
            end if
            if (upd%status%has_error()) then
               pass = .false.
               exit
            end if
            call rccsd_inter_build_tau(ints, amps, upd%inter, upd%scr)
            t1new = 0.0_dp
            !$acc update device(t1new)
            call upd%lend_front(ints)
            call rccsd_update_t1_partial(upd, ints, t1new, la)
            call upd%return_front()
            !$acc update self(t1new)
            t1sum = t1sum + t1new
            call upd%release()
         end do
         if (.not. pass) exit
         pass = relerr(t1sum, t1ref) < TOL
         if (.not. pass) exit
      end do
      call upd%release()
      !$acc exit data delete(t1new)
      pass = pass .and. own_ok
      call check(error, pass, "the T1 tau terms over "//to_string(k)//" ranks: "//to_string(relerr(t1sum, t1ref), "es9.2")// &
                 " (a refused update: "//upd%status%get_message()//")")
      call amps%release()
      call ints%release()

   contains

      pure function tau(i, j, a, b) result(v)
         !! t2(i,j,a,b) + t1(i,a) t1(j,b) of the amplitudes of this test
         integer, intent(in) :: i, j, a, b
         real(dp) :: v

         v = amps%t2(i, j, a, b) + amps%t1(i, a)*amps%t1(j, b)
      end function tau

   end subroutine test_t1_partials

   subroutine test_lov_own_slab(error)
      !! L(k,c,l,d) = 2 (kc|ld) - (kd|lc) of a rank's scratch, built with ovov overwritten by 1e30 outside the rank's last-index
      !! columns, against host loops on the true ovov, for ranks 1, 2, 3, 5 and 12 ((kd|lc) is read as ovov(l,c,k,d)). Rounding only: ovov is symmetric to the GEMM's rounding
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_ints_t) :: ints
      type(trc_rccsd_amps_t) :: amps
      type(trc_rccsd_scratch_t) :: scr
      type(trc_rccsd_layout_t) :: lay
      type(trc_rccsd_dslab_t) :: sl
      real(dp), allocatable :: ovov0(:, :, :, :)
      real(dp) :: gap, want
      integer :: ik, k, r, no, nv, b, dl, c, kk, l
      logical :: ok

      call ensure_computed()
      call build_ints(ints, amps)
      no = ints%no
      nv = ints%nv
      ovov0 = ints%ovov
      gap = 0.0_dp
      do ik = 1, size(KS)
         k = KS(ik)
         call lay%init(no, nv, k, ok)
         do r = 0, k - 1
            sl = lay%dslab(r)
            if (k == 1) sl = rccsd_layout_dslab_full(nv)
            if (sl%ncol == 0) cycle
            do b = 1, nv
               if (sl%local(b) == 0) ints%ovov(:, :, :, b) = 1.0e30_dp
            end do
            !$acc update device(ints%ovov)
            call scr%init(ints, slab=sl, lean=.true.)
            ints%ovov = ovov0
            !$acc update device(ints%ovov)
            if (scr%status%has_error()) then
               call check(error, .false., "scratch refused: "//scr%status%get_message())
               return
            end if
            !$acc update self(scr%lov)
            do dl = 1, sl%ncol
               b = sl%global(dl)
               do l = 1, no
                  do c = 1, nv
                     do kk = 1, no
                        want = 2.0_dp*ovov0(kk, c, l, b) - ovov0(kk, b, l, c)
                        gap = max(gap, abs(scr%lov(kk, c, l, dl) - want))
                     end do
                  end do
               end do
            end do
            call scr%release()
         end do
      end do
      call check(error, gap < TOL, "lov of every slab, built from its own ovov columns alone, against the host loops: "// &
                 to_string(gap, "es9.2"))
      call amps%release()
      call ints%release()
   end subroutine test_lov_own_slab

   subroutine test_lean_scratch(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_ints_t) :: ints
      type(trc_rccsd_amps_t) :: amps
      type(trc_rccsd_scratch_t) :: lean, whole
      type(trc_rccsd_update_t) :: upd
      type(trc_rccsd_ladder_options_t) :: lopts
      type(trc_rccsd_layout_t) :: lay
      integer(int64) :: no, nv, nc
      logical :: ok

      call ensure_computed()
      call build_ints(ints, amps)
      no = ints%no
      nv = ints%nv
      call lay%init(ints%no, ints%nv, 3, ok)
      nc = lay%nb(1)
      call lean%init(ints, slab=lay%dslab(1), lean=.true.)
      call check(error, .not. lean%status%has_error() .and. size(lean%lov, 4) == nc .and. &
                 size(lean%lq, kind=int64) == no*no*nc*nv .and. size(lean%pack1, kind=int64) == no*no*nv*nc, &
                 "a follower's lov, lq and pack1 hold its "//to_string(int(nc))//" columns")
      if (allocated(error)) return
      call check(error, .not. allocated(lean%lam) .and. .not. allocated(lean%n1) .and. .not. allocated(lean%bovp) .and. &
                 .not. allocated(lean%u) .and. allocated(lean%n1p) .and. allocated(lean%part_s), &
                 "and none of the arrays the first rank's Loo, Lvv and T2 terms read")
      if (allocated(error)) return
      call whole%init(ints)
      call check(error, size(whole%lov, 4) == ints%nv .and. whole%slab%ncol == ints%nv .and. allocated(whole%lam), &
                 "an unsplit scratch is as it was")
      if (allocated(error)) return
      call lean%release()
      call whole%release()
      ! the update of a follower over three ranks: its slab, lamp and the Woooo and T1 buffers; no W
      lopts%form = RCCSD_LADDER_HALF
      call upd%init(ints, lopts, follower=.true., split=trc_rccsd_split_t(3, 1))
      call check(error, .not. upd%status%has_error() .and. allocated(upd%wbuf) .and. &
                 allocated(upd%t1buf) .and. allocated(upd%red) .and. .not. allocated(upd%w%woooo) .and. &
                 upd%slab%ncol == lay%nb(1), "a follower over ranks holds the buffers of its sums, and no W")
      if (allocated(error)) return
      ! pack1, lq, n1p and lamp are lent from idle ladder arrays (water has donors for all four): not allocated between
      ! the partial sums, present while lent, and the donors are whole again after
      call check(error, all(upd%donor > 0) .and. .not. allocated(upd%scr%pack1) .and. .not. allocated(upd%scr%lq) .and. &
                 .not. allocated(upd%scr%n1p) .and. .not. allocated(upd%lamp), "a follower holds none of pack1, lq, n1p, lamp")
      if (allocated(error)) return
      call upd%lend_front(ints)
      call check(error, upd%lent .and. allocated(upd%scr%pack1) .and. allocated(upd%scr%lq) .and. allocated(upd%scr%n1p) .and. &
                 allocated(upd%lamp) .and. .not. allocated(upd%ls%taut), "lent: the four arrays exist, their donors do not")
      if (allocated(error)) return
      call upd%return_front()
      call check(error, .not. upd%lent .and. .not. allocated(upd%scr%pack1) .and. .not. allocated(upd%lamp) .and. &
                 allocated(upd%ls%taut) .and. allocated(upd%ls%ctile) .and. allocated(upd%ls%gmat), "returned: the ladder scratch whole")
      if (allocated(error)) return
      ! integrals rebuilt since `init` (another stamp): the lend still pairs with its return and refills nothing
      ints%stamp = ints%stamp + 1
      call upd%lend_front(ints)
      call check(error, upd%lent, "lent with stale integrals")
      call upd%return_front()
      ints%stamp = ints%stamp - 1
      if (allocated(error)) return
      ! released while lent: the arrays go back before anything is deleted
      call upd%lend_front(ints)
      call upd%release()
      call check(error, .not. upd%lent .and. .not. allocated(upd%ls%taut) .and. upd%stamp == 0, "release while lent")
      if (allocated(error)) return
      call upd%init(ints, lopts, split=trc_rccsd_split_t(3, 0))
      call check(error, .not. upd%status%has_error() .and. allocated(upd%w%woooo) .and. size(upd%scr%lov, 4) == lay%nb(0), &
                 "the first rank over ranks holds W and its slab of lov")
      call upd%release()
      call upd%init(ints, lopts, split=trc_rccsd_split_t(3, 7))
      call check(error, upd%status%has_error(), "a rank beyond the count is refused")
      call upd%release()
      call amps%release()
      call ints%release()
   end subroutine test_lean_scratch

end module check_rccsd_partial_suite

program check_rccsd_partial
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite
   use check_rccsd_partial_suite, only: collect_check_rccsd_partial
   implicit none
   integer :: stat

   stat = 0
   call run_testsuite(collect_check_rccsd_partial, error_unit, stat, parallel=.false.)
   if (stat > 0) then
      write (error_unit, "(i0,a)") stat, " test(s) failed"
      error stop 1
   end if
end program check_rccsd_partial
