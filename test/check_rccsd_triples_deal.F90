module check_rccsd_triples_deal_suite
   !!
   !! The block-pair deal of the occupied-driven (T) (src/post_hf/ccsd/trc_rccsd_triples_ijk.F90, WORK SHARE): the pairs
   !! (i,j) are dealt to the parts in units of D x D occupied orbitals, so that a part's block triples are built for
   !! blocks it owns whole. Pure tests (no SCF):
   !!   - the owner table is a partition of all pairs, for 1 to 6 parts and D = 1 to 4; D = 1 (and an absent D) is the
   !!     table of the single-pair deal, which `legacy_owners` below restates as it was before D existed; the loads add up
   !!     to the triples and no part exceeds the busiest of a greedy deal by more than the unit cost
   !!   - `rccsd_triples_ijk_deal_block` is a pure function of its arguments, at most the block and at least 1, and keeps the
   !!     busiest part within 2% of the pair deal's
   !!   - the cache simulation: on 60 occupied orbitals over 16 parts with 12 slots the busiest part builds strictly fewer
   !!     slices by GEMM dealt in blocks of 3 than in single pairs
   !! and, on the C1 hydrogen peroxide at the converged amplitudes (cc-pVDZ with cc-pVDZ-RIFIT, no frozen core):
   !!   - E(T) and every triple's energy for D = 1, 2, 3 and the agreed block over 1 to 3 parts, resident and store-fed, equal
   !!     the one-part D = 1 run's (TOL_IJK_TILE, TOL_IJK_TRIPLE; bitwise is reported): a part keeps its blocks whatever D is
   !!   - the slice builds of a part equal `simulate_builds`, a restatement of the cache of pin_block / ensure_slot /
   !!     cache_slot, exactly; and with D = the block, the busiest part builds strictly fewer slices by GEMM than with D = 1
   !!   - parts that planned different blocks (one with a small cache) all run the smallest: no triple is lost or counted
   !!     twice, E(T) is the one-part value
   !!   - `rccsd_triples_rank_shares` reports the triples each part really computed
   !!
   use pic_types, only: dp, int32, int64
   use pic_mpi_lib, only: comm_t, comm_world, pic_mpi_init, pic_mpi_finalize
   use pic_strings, only: to_string
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use trc_api, only: trc_basis_t, trc_pairlist_t, trc_bind_device
   use trc_scf_driver, only: trc_scf_result_t
   use trc_error, only: error_t
   use trc_rccsd_driver, only: trc_rccsd_options_t, trc_rccsd_state_t, trc_rccsd_solve
   use trc_rccsd_triples, only: rccsd_triples_rank_shares
   use trc_rccsd_triples_ijk, only: trc_rccsd_triples_ijk_scratch_t, trc_rccsd_triples_ijk_report_t, &
                                    rccsd_triples_ijk_run_scratch, rccsd_triples_ijk_pair_owners, &
                                    rccsd_triples_ijk_pair_cost, rccsd_triples_ijk_pair_index, rccsd_triples_ijk_deal_block, &
                                    rccsd_triples_ijk_plan_block, rccsd_triples_ijk_agree_deal
   use trc_rccsd_triples_dev, only: trc_rccsd_triples_dev_options_t
   use trc_rccsd_t2store, only: trc_rccsd_t2store_t, rccsd_t2store_open, rccsd_t2store_close, rccsd_t2store_fill_from_whole
   use trc_linalg, only: trc_linalg_t
   use rccsd_test_support, only: MOL_NFROZEN, load_molecule, run_scf
   implicit none
   private
   public :: collect_check_rccsd_triples_deal, close_comm

   real(dp), parameter :: TOL_IJK_TILE = 1.0e-16_dp   !! E(T) for another deal, as check_rccsd_triples
   real(dp), parameter :: TOL_IJK_TRIPLE = 1.0e-17_dp !! the energy of one triple, as check_rccsd_triples
   integer, parameter :: MOL = 2   !! the C1 hydrogen peroxide of rccsd_test_support

   logical :: computed = .false.
   logical :: comm_ready = .false.
   type(comm_t) :: run_comm
   type(trc_rccsd_state_t) :: state
   type(trc_linalg_t) :: la
   type(trc_rccsd_t2store_t) :: store
   logical :: store_ok = .false.

contains

   subroutine collect_check_rccsd_triples_deal(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("owner table: a partition for every D, D = 1 the single-pair deal", test_partition), &
                  new_unittest("deal block: pure, within bounds, balanced", test_deal_block), &
                  new_unittest("cache simulation: block deal builds fewer slices at 60 occupied, 16 parts", test_sim_large), &
                  new_unittest("h2o2: E(T) and triples independent of D and the parts, resident and store-fed", test_energy), &
                  new_unittest("h2o2: slice builds equal the cache simulation; block deal builds fewer", test_builds), &
                  new_unittest("h2o2: parts with different blocks run the agreed block (2), no triple lost", test_agreed), &
                  new_unittest("h2o2: every slice fits: pairs dealt singly, blocks uncapped, same E(T)", test_all_fit), &
                  new_unittest("h2o2: rccsd_triples_rank_shares counts what each part computed", test_shares) &
                  ]
   end subroutine collect_check_rccsd_triples_deal

   subroutine legacy_owners(no, parts, diagonal, owner)
      !! The single-pair deal restated independently of `rccsd_triples_ijk_pair_owners`: the unit is the pair, each pair
      !! goes to the least loaded part
      integer, intent(in) :: no, parts
      logical, intent(in) :: diagonal
      integer, intent(out), allocatable :: owner(:)

      integer(int64), allocatable :: load(:)
      integer, allocatable :: pi(:), pj(:)
      integer :: c, i, n, m, p

      allocate (owner(no*(no + 1)/2), load(0:max(parts, 1) - 1), pi(no + 1), pj(no + 1))
      owner = 0
      load = 0
      if (parts <= 1) return
      do c = no, 0, -1
         n = 0
         if (diagonal) then
            do i = c, no
               if (c < 1) exit
               n = n + 1
               pi(n) = i
               pj(n) = c
            end do
         else
            do i = c + 1, no
               if (c >= 1) then
                  n = n + 1
                  pi(n) = i
                  pj(n) = c
               end if
               if (i == c + 1) then
                  n = n + 1
                  pi(n) = c + 1
                  pj(n) = c + 1
               end if
            end do
         end if
         do m = 1, n
            p = minloc(load, 1) - 1
            owner(rccsd_triples_ijk_pair_index(pi(m), pj(m))) = p
            load(p) = load(p) + c
         end do
      end do
   end subroutine legacy_owners

   subroutine test_partition(error)
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NOS(4) = [1, 5, 9, 17]
      integer, allocatable :: owner(:), old(:)
      integer(int64), allocatable :: load(:)
      integer(int64) :: total, cmax
      integer :: ino, no, parts, d, i, j, idiag
      logical :: diag, ok_part, ok_old, ok_load, ok_abs

      ok_part = .true.
      ok_old = .true.
      ok_load = .true.
      ok_abs = .true.
      do idiag = 1, 2
         diag = idiag == 2
         do ino = 1, size(NOS)
            no = NOS(ino)
            do parts = 1, 6
               call legacy_owners(no, parts, diag, old)
               call rccsd_triples_ijk_pair_owners(no, parts, diag, owner)
               ok_abs = ok_abs .and. all(owner == old)
               do d = 1, 4
                  call rccsd_triples_ijk_pair_owners(no, parts, diag, owner, d)
                  ok_part = ok_part .and. size(owner) == no*(no + 1)/2 .and. all(owner >= 0 .and. owner < parts)
                  if (d == 1) ok_old = ok_old .and. all(owner == old)
                  allocate (load(0:parts - 1))
                  load = 0
                  cmax = 0
                  total = 0
                  do i = 1, no
                     do j = 1, i
                        load(owner(rccsd_triples_ijk_pair_index(i, j))) = load(owner(rccsd_triples_ijk_pair_index(i, j))) + &
                           rccsd_triples_ijk_pair_cost(i, j, diag)
                        total = total + rccsd_triples_ijk_pair_cost(i, j, diag)
                     end do
                  end do
                  ! a unit is at most d^2 pairs of cost at most no: the greedy deal leaves the busiest part within one unit of
                  ! the mean
                  cmax = int(d, int64)*d*no
                  ok_load = ok_load .and. sum(load) == total .and. &
                            maxval(load) <= (total + parts - 1)/parts + cmax
                  deallocate (load)
               end do
            end do
         end do
      end do
      call check(error, ok_part .and. ok_old .and. ok_load .and. ok_abs, "partition "//merge("ok", "NO", ok_part)// &
                 ", D = 1 is the single-pair deal "//merge("yes", "NO ", ok_old .and. ok_abs)//", loads "// &
                 merge("ok", "NO", ok_load))
   end subroutine test_partition

   subroutine test_deal_block(error)
      type(error_type), allocatable, intent(out) :: error
      integer :: d, d2, no, parts, nb
      integer, allocatable :: owner(:)
      integer(int64), allocatable :: load(:)
      integer(int64) :: base, mx
      integer :: i, j, c
      logical :: ok, seen_big

      ok = .true.
      seen_big = .false.
      do no = 1, 40, 3
         do parts = 1, 8
            do nb = 1, 12
               d = rccsd_triples_ijk_deal_block(no, parts, .false., nb)
               d2 = rccsd_triples_ijk_deal_block(no, parts, .false., nb)
               ok = ok .and. d == d2 .and. d >= 1 .and. d <= max(1, nb)
               if (d > 1) seen_big = .true.
               if (d > 1) then
                  allocate (load(0:parts - 1))
                  load = 0
                  call rccsd_triples_ijk_pair_owners(no, parts, .false., owner)
                  do i = 1, no
                     do j = 1, i
                        c = owner(rccsd_triples_ijk_pair_index(i, j))
                        load(c) = load(c) + rccsd_triples_ijk_pair_cost(i, j, .false.)
                     end do
                  end do
                  base = maxval(load)
                  load = 0
                  call rccsd_triples_ijk_pair_owners(no, parts, .false., owner, d)
                  do i = 1, no
                     do j = 1, i
                        c = owner(rccsd_triples_ijk_pair_index(i, j))
                        load(c) = load(c) + rccsd_triples_ijk_pair_cost(i, j, .false.)
                     end do
                  end do
                  mx = maxval(load)
                  ok = ok .and. 50_int64*mx <= 51_int64*base
                  deallocate (load)
               end if
            end do
         end do
      end do
      call check(error, ok .and. seen_big, "deal block: "//merge("ok", "NO", ok)//", a block above 1 was chosen "// &
                 merge("yes", "NO ", seen_big))
   end subroutine test_deal_block

   function ensure_comm() result(comm)
      type(comm_t) :: comm
      if (.not. comm_ready) then
         call pic_mpi_init()
         run_comm = comm_world()
         comm_ready = .true.
      end if
      comm = run_comm
   end function ensure_comm

   subroutine close_comm()
      !! Ends what `ensure_comm` started and gives back the state
      if (store_ok) call rccsd_t2store_close(store)
      if (computed) then
         call state%release()
         call la%release()
      end if
      if (comm_ready) call pic_mpi_finalize()
      comm_ready = .false.
   end subroutine close_comm

   subroutine ensure_computed()
      type(trc_basis_t) :: bas, aux
      type(trc_pairlist_t) :: pl
      type(trc_scf_result_t) :: res
      type(trc_rccsd_options_t) :: opts
      integer, allocatable :: zint(:)
      integer :: nocc, dev
      logical :: supported, filled
      character(len=300) :: reason

      if (computed) return
      dev = trc_bind_device(0)
      call load_molecule(MOL, bas, aux, pl, zint, nocc, supported)
      if (.not. supported) then
         print "(a)", "SKIP check_rccsd_triples_deal: this build's density-fitting kernels stop below the cc-pVDZ-RIFIT shells"
         stop 0
      end if
      call run_scf(bas, nocc, res)
      call la%init(2)
      opts%nocc = nocc
      opts%nfrozen = 0   ! all nine occupied orbitals: blocks of 2 and 3 are several blocks
      opts%conv_energy = 1.0e-12_dp
      opts%conv_amplitude = 1.0e-10_dp
      opts%max_iterations = 200
      call trc_rccsd_solve(bas, aux, pl, res%cmo(:, :, 1), res%eps(:, 1), opts, la, state)
      if (state%result%refused) error stop "check_rccsd_triples_deal: the converged run was refused: "// &
         trim(state%result%message)
      call rccsd_t2store_open(store, ensure_comm(), state%ints%no, state%ints%nv, reason)
      call rccsd_t2store_fill_from_whole(store, state%amps%t2, filled)
      store_ok = len_trim(reason) == 0 .and. filled
      call pl%release()
      call aux%release()
      call bas%release()
      computed = .true.
   end subroutine ensure_computed

   subroutine options(o, nslots, fed, parts, part, d, cap)
      !! Options for a run of `nslots` slices (the cache) of this state
      type(trc_rccsd_triples_dev_options_t), intent(out) :: o
      integer, intent(in) :: nslots, parts, part, d, cap
      logical, intent(in) :: fed

      o%slice_bytes = int(nslots, int64)*8_int64*state%ints%nv**2*(state%ints%nv + state%ints%no)
      o%store_fed = fed
      o%parts = parts
      o%part = part
      o%deal_block = d
      o%block_cap = cap
   end subroutine options

   subroutine run_part(o, e_one, e_trip, ts)
      !! One part's run; `ts` is left initialised for the caller (counters), to be released by it
      type(trc_rccsd_triples_dev_options_t), intent(in) :: o
      real(dp), intent(out) :: e_one
      real(dp), allocatable, intent(out) :: e_trip(:)
      type(trc_rccsd_triples_ijk_scratch_t), intent(out) :: ts

      type(error_t) :: status

      call ts%init(state%ints, o)
      if (ts%status%has_error()) error stop "check_rccsd_triples_deal: "//ts%status%get_message()
      call rccsd_triples_ijk_run_scratch(state%ints, state%amps, ts, la, e_one, status, e_trip, store)
      if (status%has_error()) error stop "check_rccsd_triples_deal: "//status%get_message()
   end subroutine run_part

   subroutine test_energy(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_triples_dev_options_t) :: o
      type(trc_rccsd_triples_ijk_scratch_t) :: ts
      real(dp), allocatable :: t_ref(:), t_part(:), t_sum(:)
      real(dp) :: e_ref, e_part, e_sum, worst_e, worst_t
      integer :: nslots, parts, ip, d, ifed
      logical :: ok, bitwise

      call ensure_computed()
      ok = store_ok
      bitwise = .true.
      worst_e = 0.0_dp
      worst_t = 0.0_dp
      do ifed = 1, 2
         do nslots = 4, 12, 4
            call options(o, nslots, ifed == 2, 1, 0, 1, 0)
            call run_part(o, e_ref, t_ref, ts)
            call ts%release()
            do parts = 1, 3
               do d = 1, 4
                  allocate (t_sum(size(t_ref)))
                  t_sum = 0.0_dp
                  e_sum = 0.0_dp
                  do ip = 0, parts - 1
                     call options(o, nslots, ifed == 2, parts, ip, d, 0)
                     call run_part(o, e_part, t_part, ts)
                     call ts%release()
                     e_sum = e_sum + e_part
                     t_sum = t_sum + t_part
                  end do
                  worst_e = max(worst_e, abs(e_sum - e_ref))
                  worst_t = max(worst_t, maxval(abs(t_sum - t_ref)))
                  bitwise = bitwise .and. all(t_sum == t_ref)
                  deallocate (t_sum)
               end do
            end do
         end do
      end do
      ok = ok .and. worst_e < TOL_IJK_TILE .and. worst_t < TOL_IJK_TRIPLE
      call check(error, ok, "E(T) |dE| "//to_string(worst_e, "es9.2")//", worst triple "//to_string(worst_t, "es9.2")// &
                 ", triples bitwise "//merge("yes", "no ", bitwise)//", store "//merge("open", "NOT ", store_ok))
   end subroutine test_energy

   subroutine simulate_builds(no, nslot, nblock, owner, part, diagonal, ngemm, ncopy)
      !! The slice builds of one part, restating the cache of `pin_block`, `ensure_slot` and `cache_slot` on the pairs the part
      !! owns: block triples (ib,jb,kb) visited with kb fastest, only where an owned pair has a k in kb; the slices
      !! A'(o) of the blocks ib and jb and A2'(o) of jb and kb pinned in order of orbital, then layout; a missing one goes
      !! to the first empty slot, else the least recently used one not stamped with this block triple's tick; a build is a
      !! copy when the other layout of the orbital is cached
      integer, intent(in) :: no, nslot, nblock, part
      integer, intent(in) :: owner(:)
      logical, intent(in) :: diagonal
      integer(int64), intent(out) :: ngemm, ncopy

      integer, allocatable :: orb_slot(:), slot_orb(:), kmax(:, :)
      integer(int64), allocatable :: slot_used(:)
      integer(int64) :: tick
      integer :: nb, i, j, km, ib, jb, kb, o, layout, ob, key, q, s, other

      nb = (no + nblock - 1)/nblock
      allocate (orb_slot(2*no), slot_orb(nslot), slot_used(nslot), kmax(nb, nb))
      orb_slot = 0
      slot_orb = 0
      slot_used = 0
      kmax = 0
      tick = 0
      ngemm = 0
      ncopy = 0
      do i = 1, no
         do j = 1, i
            if (owner(rccsd_triples_ijk_pair_index(i, j)) /= part) cycle
            km = j
            if (i == j .and. .not. diagonal) km = j - 1
            if (km < 1) cycle
            kmax((i - 1)/nblock + 1, (j - 1)/nblock + 1) = max(kmax((i - 1)/nblock + 1, (j - 1)/nblock + 1), km)
         end do
      end do
      do ib = 1, nb
         do jb = 1, ib
            if (kmax(ib, jb) == 0) cycle
            do kb = 1, jb
               if ((kb - 1)*nblock + 1 > kmax(ib, jb)) exit
               tick = tick + 1
               do o = 1, no
                  ob = (o - 1)/nblock + 1
                  do layout = 1, 2
                     key = o + no*(layout - 1)
                     if (reads(ob, layout, ib, jb, kb) .and. orb_slot(key) /= 0) slot_used(orb_slot(key)) = tick
                  end do
               end do
               do o = 1, no
                  ob = (o - 1)/nblock + 1
                  do layout = 1, 2
                     if (.not. reads(ob, layout, ib, jb, kb)) cycle
                     key = o + no*(layout - 1)
                     if (orb_slot(key) /= 0) cycle
                     s = 0
                     do q = 1, nslot
                        if (slot_orb(q) == 0) then
                           s = q
                           exit
                        end if
                     end do
                     if (s == 0) then
                        do q = 1, nslot
                           if (slot_used(q) == tick) cycle
                           if (s == 0) then
                              s = q
                           else if (slot_used(q) < slot_used(s)) then
                              s = q
                           end if
                        end do
                     end if
                     if (s == 0) error stop "check_rccsd_triples_deal: the simulated cache is too small"
                     if (slot_orb(s) /= 0) orb_slot(slot_orb(s)) = 0
                     other = orb_slot(o + no*(2 - layout))
                     if (other /= 0) then
                        ncopy = ncopy + 1
                     else
                        ngemm = ngemm + 1
                     end if
                     slot_orb(s) = key
                     orb_slot(key) = s
                     slot_used(s) = tick
                  end do
               end do
            end do
         end do
      end do
   end subroutine simulate_builds

   pure function reads(ob, layout, ib, jb, kb) result(r)
      integer, intent(in) :: ob, layout, ib, jb, kb
      logical :: r
      if (layout == 1) then
         r = ob == ib .or. ob == jb
      else
         r = ob == jb .or. ob == kb
      end if
   end function reads

   subroutine test_sim_large(error)
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NO = 60, PARTS = 16, NSLOT = 12, B = 3
      integer, allocatable :: owner(:)
      integer(int64) :: ng, nc, worst_one, worst_blk
      integer :: ip

      worst_one = 0
      worst_blk = 0
      call rccsd_triples_ijk_pair_owners(NO, PARTS, .false., owner)
      do ip = 0, PARTS - 1
         call simulate_builds(NO, NSLOT, B, owner, ip, .false., ng, nc)
         worst_one = max(worst_one, ng)
      end do
      call rccsd_triples_ijk_pair_owners(NO, PARTS, .false., owner, B)
      do ip = 0, PARTS - 1
         call simulate_builds(NO, NSLOT, B, owner, ip, .false., ng, nc)
         worst_blk = max(worst_blk, ng)
      end do
      print "(a,i0,a,i0)", "  check_rccsd_triples_deal simulation, 60 occupied, 16 parts, 12 slots: D = 1 ", worst_one, &
         ", D = 3 ", worst_blk
      call check(error, worst_blk < worst_one, "simulated GEMM builds of the busiest part: D = 1 "//to_string(worst_one)// &
                 ", D = 3 "//to_string(worst_blk))
   end subroutine test_sim_large

   subroutine test_builds(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_triples_dev_options_t) :: o
      type(trc_rccsd_triples_ijk_scratch_t) :: ts
      real(dp) :: e
      real(dp), allocatable :: t(:)
      integer, allocatable :: owner(:)
      integer(int64) :: ng, nc, worst_one, worst_blk
      integer :: nslots, parts, ip, no, nblock
      logical :: ok, fewer

      call ensure_computed()
      no = state%ints%no
      ok = .true.
      fewer = .true.
      do nslots = 8, 12, 4
         do parts = 2, 4
            worst_one = 0
            worst_blk = 0
            do ip = 0, parts - 1
               call options(o, nslots, .false., parts, ip, 1, 0)
               call run_part(o, e, t, ts)
               nblock = ts%nblock
               call simulate_builds(no, ts%nslot, nblock, ts%owner, ip, .false., ng, nc)
               ok = ok .and. ng == ts%ngemm_builds .and. nc == ts%ncopy_builds
               worst_one = max(worst_one, ts%ngemm_builds)
               call ts%release()
               call options(o, nslots, .false., parts, ip, nblock, 0)
               call run_part(o, e, t, ts)
               call rccsd_triples_ijk_pair_owners(no, parts, .false., owner, nblock)
               call simulate_builds(no, ts%nslot, ts%nblock, owner, ip, .false., ng, nc)
               ok = ok .and. ng == ts%ngemm_builds .and. nc == ts%ncopy_builds
               worst_blk = max(worst_blk, ts%ngemm_builds)
               call ts%release()
            end do
            print "(a,i0,a,i0,a,i0,a,i0,a,i0)", "  check_rccsd_triples_deal builds: slots ", nslots, ", parts ", parts, &
               ", block ", nblock, ", busiest part by GEMM: D = 1 ", worst_one, ", D = block ", worst_blk
            ! at 12 slices (blocks of 3) the 9 occupied orbitals nearly fit the cache, whose floor is one build per slice
            if (nslots == 8) fewer = fewer .and. worst_blk < worst_one
         end do
      end do
      call check(error, ok .and. fewer, "builds equal the simulation "//merge("yes", "NO ", ok)// &
                 ", the block deal builds fewer by GEMM (8 slices) "//merge("yes", "NO ", fewer))
   end subroutine test_builds

   subroutine test_agreed(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_triples_dev_options_t) :: o
      type(trc_rccsd_triples_ijk_scratch_t) :: ts
      real(dp), allocatable :: t_ref(:), t_part(:), t_sum(:)
      real(dp) :: e_ref, e_part, e_sum
      integer(int64) :: computed_sum
      integer :: parts, ip, own, agreed, d, cap, ifed
      integer(int64) :: expect
      logical :: ok, blocks_ok

      call ensure_computed()
      ok = store_ok
      blocks_ok = .true.
      parts = 3
      expect = state%ints%no*(state%ints%no + 1)*(state%ints%no + 2)/6 - state%ints%no
      do ifed = 1, 2
         ! the parts' own blocks: a small cache on part 0 (8 slots, block 2), a larger one on the others (12 slots, block 3)
         agreed = huge(1)
         do ip = 0, parts - 1
            call options(o, merge(8, 12, ip == 0), ifed == 2, parts, ip, 1, 0)
            own = rccsd_triples_ijk_plan_block(state%ints, o)
            agreed = min(agreed, own)
         end do
         ! the larger caches would run blocks of 3 on their own: a cap that bites is a run at d, not at their own block
         blocks_ok = blocks_ok .and. agreed == 2
         call rccsd_triples_ijk_agree_deal(state%ints%no, parts, .false., agreed, d, cap)
         blocks_ok = blocks_ok .and. d == 2 .and. cap == d
         call options(o, 12, ifed == 2, 1, 0, 1, agreed)
         call run_part(o, e_ref, t_ref, ts)
         call ts%release()
         allocate (t_sum(size(t_ref)))
         t_sum = 0.0_dp
         e_sum = 0.0_dp
         computed_sum = 0
         do ip = 0, parts - 1
            call options(o, merge(8, 12, ip == 0), ifed == 2, parts, ip, d, cap)
            call run_part(o, e_part, t_part, ts)
            blocks_ok = blocks_ok .and. ts%nblock == d
            computed_sum = computed_sum + ts%ncomputed
            call ts%release()
            e_sum = e_sum + e_part
            t_sum = t_sum + t_part
         end do
         ok = ok .and. computed_sum == expect .and. abs(e_sum - e_ref) < TOL_IJK_TILE .and. &
              maxval(abs(t_sum - t_ref)) < TOL_IJK_TRIPLE
         deallocate (t_sum)
      end do
      call check(error, ok .and. blocks_ok, "agreed block "//merge("ok", "NO", blocks_ok)//", no triple lost or doubled "// &
                 merge("yes", "NO ", ok))
   end subroutine test_agreed

   subroutine test_all_fit(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_triples_dev_options_t) :: o
      type(trc_rccsd_triples_ijk_scratch_t) :: ts
      real(dp), allocatable :: t_ref(:), t_part(:), t_sum(:)
      real(dp) :: e_ref, e_part, e_sum
      integer(int64) :: computed_sum, expect
      integer :: parts, ip, own, agreed, d, cap, no, ifed
      logical :: ok, blocks_ok

      call ensure_computed()
      no = state%ints%no
      ok = store_ok
      blocks_ok = .true.
      parts = 3
      expect = int(no, int64)*(no + 1)*(no + 2)/6 - no
      ! the pure rule: a cache that holds the occupied space deals singly and leaves the blocks to the cache
      call rccsd_triples_ijk_agree_deal(no, parts, .false., no, d, cap)
      blocks_ok = blocks_ok .and. d == 1 .and. cap == 0
      call rccsd_triples_ijk_agree_deal(no, parts, .false., 0, d, cap)
      blocks_ok = blocks_ok .and. d == 1 .and. cap == 0
      do ifed = 1, 2
         agreed = huge(1)
         do ip = 0, parts - 1
            call options(o, 2*no, ifed == 2, parts, ip, 1, 0)
            own = rccsd_triples_ijk_plan_block(state%ints, o)
            agreed = min(agreed, own)
         end do
         ! a store-fed block is cut to the staged block (stage budget), so only the resident route reaches `no`
         if (ifed == 1) blocks_ok = blocks_ok .and. agreed == no
         call rccsd_triples_ijk_agree_deal(no, parts, .false., agreed, d, cap)
         if (agreed == no) blocks_ok = blocks_ok .and. d == 1 .and. cap == 0
         call options(o, 2*no, ifed == 2, 1, 0, 1, 0)
         call run_part(o, e_ref, t_ref, ts)
         call ts%release()
         allocate (t_sum(size(t_ref)))
         t_sum = 0.0_dp
         e_sum = 0.0_dp
         computed_sum = 0
         do ip = 0, parts - 1
            call options(o, 2*no, ifed == 2, parts, ip, d, cap)
            call run_part(o, e_part, t_part, ts)
            ! no cap: the block is the cache's, every slice built once
            if (ifed == 1) blocks_ok = blocks_ok .and. ts%nblock == no .and. ts%ngemm_builds + ts%ncopy_builds <= 2*no
            computed_sum = computed_sum + ts%ncomputed
            call ts%release()
            e_sum = e_sum + e_part
            t_sum = t_sum + t_part
         end do
         ok = ok .and. computed_sum == expect .and. abs(e_sum - e_ref) < TOL_IJK_TILE .and. &
              maxval(abs(t_sum - t_ref)) < TOL_IJK_TRIPLE
         deallocate (t_sum)
      end do
      call check(error, ok .and. blocks_ok, "all slices fit: single pairs, no cap "//merge("ok", "NO", blocks_ok)// &
                 ", no triple lost or doubled "//merge("yes", "NO ", ok))
   end subroutine test_all_fit

   subroutine test_shares(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_rccsd_triples_dev_options_t) :: o
      type(trc_rccsd_triples_ijk_scratch_t) :: ts
      type(trc_rccsd_triples_ijk_report_t) :: rep
      real(dp), allocatable :: share(:), t(:)
      real(dp) :: e
      integer :: parts, ip, d
      logical :: ok, good

      call ensure_computed()
      ok = .true.
      parts = 3
      do d = 1, 3, 2
         do ip = 0, parts - 1
            call options(o, 12, .false., parts, ip, d, d)
            call run_part(o, e, t, ts)
            rep%ncomputed = ts%ncomputed
            rep%ngemm_builds = ts%ngemm_builds
            call ts%release()
            call rccsd_triples_rank_shares(state%ints%no, parts, ip, .false., d, rep, share, good)
            ok = ok .and. good .and. nint(share(ip + 1)) == rep%ncomputed
         end do
      end do
      call check(error, ok, "rccsd_triples_rank_shares counts the triples the parts computed "//merge("yes", "NO ", ok))
   end subroutine test_shares

end module check_rccsd_triples_deal_suite

program check_rccsd_triples_deal
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite
   use check_rccsd_triples_deal_suite, only: collect_check_rccsd_triples_deal, close_comm
   implicit none
   integer :: stat

   stat = 0
   call run_testsuite(collect_check_rccsd_triples_deal, error_unit, stat, parallel=.false.)
   call close_comm()
   if (stat > 0) then
      write (error_unit, "(i0, a)") stat, " test(s) failed"
      error stop 1
   end if
end program check_rccsd_triples_deal
