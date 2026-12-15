module trc_rccsd_ledger
   !!
   !! The device bytes one rank holds in the SLAB form of the RI-CCSD update (trc_rccsd_update, SLABS), itemised, as a pure
   !! function of the sizes: no allocation is made or measured. It is what `init`, `set_share` and `slab_enable` of the update
   !! allocate on the rank when the slab form is INTENDED (every array is its own allocation: nothing is lent), so that
   !!   - the update refuses a rank that lacks the bytes BEFORE it allocates anything, naming the bytes it needs and the bytes
   !!     free (there is no fallback to the whole form: trc_rccsd_driver, SLAB ROUTE),
   !!   - `--logger verbose` prints it per rank, and
   !!   - a check compares it with the sizes of the arrays the update really holds (test/standalone/rccsd_mpi.F90, the slab
   !!     ledger), which keeps it from drifting from the allocations.
   !! Host copies are the same size again and are not counted. Not counted: `amps` (but its own columns of t2,
   !! `t2own`, are an item), `newamps`, the DIIS history beyond its least device size (trc_rccsd_diis, trc_rccsd_ddiis, below),
   !! which the run allocates before and after the update, and the host array `red` of the partial sums.
   !!
   !! TAU is the rank's own slab (o^2 v ncol): every reader of a rank reads its own virtuals in the last index, and the visiting
   !! panels of the owned ladder (o^2 v c_tile, `ls panel`) are formed on the fly from t2 and t1.
   !!
   !! THE INTEGRAL SLABS. With `spec%ints_own` (the integral build made `ovov` and `oovv` as the rank's own columns,
   !! `own_cols`) the two slabs, o^2 v ncol each, and ooov, o^3 ncol, are items too (`ints ovov`, `ints oovv`, `ints ooov`,
   !! `early`): the build allocated them
   !! BEFORE the update, so the free memory the update's fit check reads has them already taken, and `total` (what the check
   !! compares with the free bytes) leaves them out; `early` is their sum. No o^2 v^2 array is held on the route: the
   !! (ov|ov) the ring rows need for every d is formed from b_ov in panels of the batch (trc_rccsd_w, `amplitude_rows`) inside
   !! the f1 it shares with n1p (`scr n1p` is sized to hold it, `rccsd_w_slab_scratch_sizes`).
   !!
   !! `scr%lam` and `lamp` are o^3 ncol: the own columns c of 2 ooov(k,i,l,c) - ooov(l,i,k,c). Their readers are partial sums over
   !! the rank's c that the existing allreduces add (Loo, the T1 lam term, the base of Woooo). With `ints_own` the integral block
   !! ooov is the own columns too (`ints ooov`, o^3 ncol, `early`). No o^3 v array is held on the route.
   !! The whole t2, the transfer staging and the whole DIIS vector are not allocated on the route.
   !!
   !! THE DIIS HISTORY is allocated after the update. Its least device size (the host ring's two columns and the two staging
   !! segments: 4 segments) is the item `diis seg`, `late`: not in `total`, which is what the update holds, but in `late`, which
   !! the fit check adds to it.
   !!
   !! A rank without columns holds neither the raw rows nor their dressed copy (`vv rows`, `ls bown`).
   !! The first rank and a follower differ in two entries: the first rank holds Woooo (o^4) where a follower holds its partial
   !! Woooo (o^4) and the partial T1 terms (o v). The ladder's scratch is the owned form's (trc_rccsd_ladder,
   !! `rccsd_ladder_owned_sizes`), planned from the sizes and the options alone, not from the free memory.
   use pic_types, only: dp, int64
   use pic_strings, only: to_string
   use trc_rccsd_layout, only: trc_rccsd_layout_t, trc_rccsd_dslab_t
   use trc_rccsd_exch, only: rccsd_exch_buffer_lengths
   use trc_rccsd_ladder, only: trc_rccsd_ladder_options_t, rccsd_ladder_owned_sizes, RCCSD_OWNED_NSIZE, RCCSD_OWNED_NAMES
   use trc_rccsd_w, only: rccsd_w_slab_scratch_sizes
   implicit none
   private

   integer, parameter, public :: RCCSD_LEDGER_MAX = 40  !! the most items `rccsd_slab_ledger` returns

   type, public :: trc_rccsd_ledger_item_t
      character(len=16) :: name = ""   !! the array, as the update names it
      integer(int64) :: bytes = 0      !! its device bytes
      logical :: early = .false.       !! allocated by the integral build, before the update
      logical :: late = .false.        !! allocated by the run AFTER the update (the distributed DIIS history): it is not in `total`
                                       !! (the update holds no such array) but the fit check reserves it (`led%late`)
      logical :: fixed = .false.       !! the same size on every rank, whatever the rank count (o^3 v, o v naux, o^4 and the
                                       !! owned ladder's tile arrays): adding ranks does not shrink it
   end type trc_rccsd_ledger_item_t

   type, public :: trc_rccsd_ledger_spec_t
      !! What the ledger of a rank is a function of
      integer :: no = 0       !! active occupied
      integer :: nv = 0       !! virtual
      integer :: naux = 0     !! auxiliary functions
      integer :: nranks = 1   !! ranks of the run
      integer :: rank = 0     !! this rank, 0-based
      logical :: ints_own = .false.
      !! the integrals' `ovov` and `oovv` are this rank's own columns (`ints%own_cols`): they are items, `early`
      type(trc_rccsd_ladder_options_t) :: ladder  !! the ladder's options: only c_tile, d_batch and budget_bytes are read
   end type trc_rccsd_ledger_spec_t

   type, public :: trc_rccsd_ledger_t
      !! The itemised bytes of one rank
      type(trc_rccsd_ledger_item_t) :: items(RCCSD_LEDGER_MAX)  !! `items(1:n)`
      integer :: n = 0                  !! how many items
      integer(int64) :: total = 0       !! the sum of the items the UPDATE allocates (not the `early` ones)
      integer(int64) :: late = 0        !! the sum of the `late` items: the least the DIIS history takes on the device
      integer(int64) :: early = 0       !! the sum of the items the integral build made before it (`ints ovov`, `oovv`, `ooov`)
      integer(int64) :: tile_bytes = 0  !! of `total`, the dressed tile and the visiting panel (`ls ctile`, `ls panel`): the
                                        !! only items a free-memory bound (`tile_cap_bytes` of the ladder options) shrinks
      integer :: c_tile = 0             !! the owned ladder's plan: rows c per tile
      integer :: d_batch = 0            !! and virtuals d per pass
      logical :: ok = .false.           !! false when the virtuals cannot be split over that many ranks (nothing else is set)
   end type trc_rccsd_ledger_t

   public :: rccsd_ledger_slab, rccsd_ledger_refusal_advice, rccsd_ledger_fits, rccsd_ledger_rank_need, TILE_FREE_FRACTION

   real(dp), parameter :: TILE_FREE_FRACTION = 0.8_dp
   !! the part of the free device memory the other items leave that the owned ladder's tile arrays may take (the cap the ranks
   !! agree on, `rccsd_update_tile_cap`); the rest stays free for what no ledger item holds (cuBLAS workspaces, the staging of a
   !! CUDA-aware transfer, the transient of the partial sums, batched-GEMM pointer arrays)

contains

   pure subroutine rccsd_ledger_slab(spec, led)
      !! The items of rank `spec%rank` of `spec%nranks` for `spec%ladder`'s options, in `led`
      type(trc_rccsd_ledger_spec_t), intent(in) :: spec
      type(trc_rccsd_ledger_t), intent(out) :: led

      type(trc_rccsd_layout_t) :: lay
      type(trc_rccsd_dslab_t) :: sl
      integer(int64) :: o, v, o2, o3, nc, nov, nsub, nblk, nvis, n1len, n1plen, n1len1, n1plen1
      integer(int64) :: ns(RCCSD_OWNED_NSIZE)
      integer :: c, d, k, no, nv, naux
      logical :: lead

      no = spec%no
      nv = spec%nv
      naux = spec%naux
      call lay%init(no, nv, spec%nranks, led%ok)
      if (led%ok) led%ok = spec%rank >= 0 .and. spec%rank < spec%nranks
      if (.not. led%ok) return
      lead = spec%rank == 0
      o = no
      v = nv
      o2 = o*o
      o3 = o2*o
      sl = lay%dslab(spec%rank)
      nc = sl%ncol
      nov = o*v
      call rccsd_ladder_owned_sizes(no, nv, naux, int(nc), spec%ladder, c, d, ns)
      led%c_tile = c
      led%d_batch = d
      ! the partial sums' scratch (trc_rccsd_inter, `scratch_init`): lov and lq hold the own columns
      if (spec%ints_own) then
         call add_item(led, "ints ovov", o2*v*nc, early=.true.)
         call add_item(led, "ints oovv", o2*v*nc, early=.true.)
         call add_item(led, "ints ooov", o3*nc, early=.true.)
      end if
      call add_item(led, "scr lov", o2*v*nc)
      call add_item(led, "scr part", 2_int64*nov)
      call add_item(led, "scr lq", o2*v*nc)
      call add_item(led, "scr pack1", o2*v*nc)
      ! n1 and n1p hold o ncol naux and the ring rows' work arrays (`rccsd_w_slab_scratch_sizes`); at one column that is the
      ! least, the rest of the item shrinks with the ranks. b_ov permuted (bovp) is not held on this route
      call rccsd_w_slab_scratch_sizes(no, nv, naux, int(nc), n1len, n1plen)
      call rccsd_w_slab_scratch_sizes(no, nv, naux, 1, n1len1, n1plen1)
      call add_item(led, "scr n1p", n1plen, fixed=n1plen == n1plen1)
      call add_item(led, "scr lam", o3*nc)
      call add_item(led, "scr n1", n1len, fixed=n1len == n1len1)
      call add_item(led, "scr u", int(naux, int64), fixed=.true.)
      call add_item(led, "lamp", o3*nc)
      call add_item(led, "sm1", o3*max(nc, merge(1_int64, 0_int64, lead)))
      if (lead) then
         call add_item(led, "woooo", o2*o2, fixed=.true.)
      else
         call add_item(led, "wbuf", o2*o2, fixed=.true.)
         call add_item(led, "t1buf", nov, fixed=.true.)
      end if
      ! the result slab of the ladder type: S^T and the DIIS step, then da and xa of the rows
      call add_item(led, "lad h", o2*v*2_int64*nc)
      do k = 1, RCCSD_OWNED_NSIZE
         call add_item(led, "ls "//trim(RCCSD_OWNED_NAMES(k)), ns(k), fixed=any(k == [1, 6, 8]))
      end do
      led%tile_bytes = 8_int64*(ns(1) + ns(8))
      if (nc > 0) call add_item(led, "ls bown", v*nc*naux)
      call add_item(led, "inter tau", o2*v*nc)
      call add_item(led, "inter small", 2_int64*o2 + 2_int64*v*v + nov, fixed=.true.)
      call rccsd_exch_buffer_lengths(lay, nsub, nblk)
      if (spec%nranks > 1) then
         call add_item(led, "ex sbuf", nsub)
         call add_item(led, "ex rbuf", max(nsub, nblk))
      end if
      call add_item(led, "t2s", o2*v*nc)
      ! the rank's own columns of the old t2 (trc_rccsd_inter, `own_init`: the amplitudes' array, made by the driver's setup)
      call add_item(led, "amps t2own", o2*v*nc)
      ! the two visiting buffers of the ring pass, each the widest slab (`slab_ring_pass`)
      if (spec%nranks > 1) then
         nvis = 0
         do k = 0, spec%nranks - 1
            nvis = max(nvis, lay%slab_elems(k))
         end do
         call add_item(led, "ring vis", 2_int64*max(nvis, 1_int64))
      end if
      ! the distributed DIIS history (trc_rccsd_ddiis, dd_setup) is allocated after the update: on the device it takes
      ! (history length + 2) segments, which the driver keeps there only while they fit DIIS_FREE_FRACTION of the free memory;
      ! otherwise the ring is on the host and the device holds the two columns a push reads and the two staging segments
      ! (trc_rccsd_diis, HOST HISTORY): 4 segments, the least it ever takes
      if (spec%nranks > 1) call add_item(led, "diis seg", 4_int64*lay%diis_len(spec%rank), late=.true.)
      if (nc > 0) call add_item(led, "vv rows", v*nc*naux)
   end subroutine rccsd_ledger_slab

   pure subroutine add_item(led, name, elements, early, fixed, late)
      !! One more item: `elements` doubles under `name`; `early` ones are in `led%early`, not in `led%total`
      type(trc_rccsd_ledger_t), intent(inout) :: led
      character(len=*), intent(in) :: name
      integer(int64), intent(in) :: elements
      logical, intent(in), optional :: early, fixed, late

      led%n = led%n + 1
      led%items(led%n)%name = name
      led%items(led%n)%bytes = 8_int64*elements
      if (present(early)) led%items(led%n)%early = early
      if (present(fixed)) led%items(led%n)%fixed = fixed
      if (present(late)) led%items(led%n)%late = late
      if (led%items(led%n)%early) then
         led%early = led%early + led%items(led%n)%bytes
      else if (led%items(led%n)%late) then
         led%late = led%late + led%items(led%n)%bytes
      else
         led%total = led%total + led%items(led%n)%bytes
      end if
   end subroutine add_item

   function rccsd_ledger_refusal_advice(spec, free_bytes) result(text)
      !! What to tell a rank whose ledger (`spec`) does not fit `free_bytes`: its three largest items, which of them do not
      !! shrink with the rank count, and advice that is true for them. The least rank count that fits is searched with the
      !! owned ladder's tile cut to one row (the plan cuts it to the memory that is left), with the `early` items of each
      !! candidate count (`rccsd_ledger_fits`), up to the virtuals.
      type(trc_rccsd_ledger_spec_t), intent(in) :: spec
      integer(int64), intent(in) :: free_bytes
      character(len=:), allocatable :: text

      type(trc_rccsd_ledger_t) :: led, floor_led
      type(trc_rccsd_ledger_spec_t) :: sp
      integer(int64) :: fixed_sum, gross
      integer(int64) :: best(3)
      integer :: top(3)
      integer :: k, j, n
      logical :: found

      call rccsd_ledger_slab(spec, led)
      text = ""
      if (.not. led%ok) return
      top = 0
      best = -1
      do k = 1, led%n
         if (led%items(k)%early) cycle
         do j = 1, 3
            if (led%items(k)%bytes > best(j)) then
               best(j + 1:3) = best(j:2)
               top(j + 1:3) = top(j:2)
               best(j) = led%items(k)%bytes
               top(j) = k
               exit
            end if
         end do
      end do
      text = " The largest items are"
      do j = 1, 3
         if (top(j) == 0) cycle
         text = text//" "//trim(led%items(top(j))%name)//" "//to_string(real(led%items(top(j))%bytes, dp)/1.0e9_dp, "f0.3")//" GB"
         if (led%items(top(j))%fixed) text = text//" (does not shrink with the ranks)"
         if (j < 3) then
            if (top(j + 1) /= 0) text = text//","
         end if
      end do
      text = text//"."
      sp = spec
      sp%ladder%c_tile = 1
      call rccsd_ledger_slab(sp, floor_led)
      fixed_sum = 0
      do k = 1, floor_led%n
         if (floor_led%items(k)%fixed .and. .not. floor_led%items(k)%early) fixed_sum = fixed_sum + floor_led%items(k)%bytes
      end do
      if (fixed_sum >= free_bytes + led%early) then
         text = text//" The items that do not shrink with the ranks (o^3 v and o v naux arrays, o^4 arrays, one row of"// &
                " the ladder tile) need "//to_string(real(fixed_sum, dp)/1.0e9_dp, "f0.3")//" GB on every rank, as much as"// &
                " is free or more: no number of ranks fits, a device with more memory is needed."
         return
      end if
      found = .false.
      gross = free_bytes + led%early
      do n = spec%nranks + 1, spec%nv
         sp = spec
         sp%nranks = n
         if (rccsd_ledger_fits(sp, gross)) then
            found = .true.
            exit
         end if
      end do
      if (found) then
         text = text//" Use at least "//to_string(n)//" ranks (the items that shrink do so with the ranks; the fixed ones"// &
                " need "//to_string(real(fixed_sum, dp)/1.0e9_dp, "f0.3")//" GB)."
      else
         text = text//" No rank count up to the number of virtuals fits (the fixed items need "// &
                to_string(real(fixed_sum, dp)/1.0e9_dp, "f0.3")//" GB): a device with more memory is needed."
      end if
   end function rccsd_ledger_refusal_advice

   subroutine rccsd_ledger_rank_need(spec, need, ok)
      !! The one memory rule of the slab route for the rank `spec%rank`, in bytes counted BEFORE its `early` items (the integral
      !! slabs) were taken: the ledger with the ladder's tile cut to ONE row (the plan cuts the tile to what is left) plus the
      !! `late` reserve, with the one row within TILE_FREE_FRACTION of what the other items leave, as the agreed cap offers it
      !! (`rccsd_update_tile_report`). The rank fits in `gross` bytes when `need <= gross`; a caller that measured the free
      !! memory after the integrals subtracts the rank's `early` items from `need`. Both the refusal of `init` and the rank
      !! count its advice names use it, so the advised count is accepted and one fewer is refused by the same rule. `ok` is
      !! false (nothing to say) where the ledger cannot be made
      type(trc_rccsd_ledger_spec_t), intent(in) :: spec
      integer(int64), intent(out) :: need
      logical, intent(out) :: ok

      type(trc_rccsd_ledger_spec_t) :: sp
      type(trc_rccsd_ledger_t) :: fl
      integer(int64) :: others, rem

      need = 0_int64
      sp = spec
      sp%ladder%c_tile = 1
      call rccsd_ledger_slab(sp, fl)
      ok = fl%ok
      if (.not. ok) return
      others = fl%total - fl%tile_bytes + fl%late + fl%early
      ! the least remainder whose TILE_FREE_FRACTION holds the row, exact against the same real comparison the offer makes
      rem = int(real(fl%tile_bytes, dp)/TILE_FREE_FRACTION, int64)
      do while (real(fl%tile_bytes, dp) > TILE_FREE_FRACTION*real(rem, dp))
         rem = rem + 1
      end do
      do while (rem > 1 .and. real(fl%tile_bytes, dp) <= TILE_FREE_FRACTION*real(rem - 1, dp))
         rem = rem - 1
      end do
      need = others + max(rem, 1_int64)
   end subroutine rccsd_ledger_rank_need

   function rccsd_ledger_fits(spec, gross_bytes) result(fits)
      !! True when the slab route fits `spec%nranks` ranks in `gross_bytes` of device memory counted BEFORE the integral slabs
      !! (the `early` items, which shrink with the ranks, are part of what is tested: a caller that measured the free memory
      !! after its own build adds its `early` back). Each rank is tested by `rccsd_ledger_rank_need`, the rule
      !! `init` refuses by, on the ranks the layout makes the largest: the first, the last, and the ones with the most columns,
      !! the largest slab and the longest segment of the DIIS history (the widest slab decides, not the ends)
      type(trc_rccsd_ledger_spec_t), intent(in) :: spec
      integer(int64), intent(in) :: gross_bytes
      logical :: fits

      type(trc_rccsd_layout_t) :: lay
      type(trc_rccsd_ledger_spec_t) :: sp
      type(trc_rccsd_dslab_t) :: sl, sl_best
      integer, parameter :: NCAND = 5
      integer :: cand(NCAND)
      integer :: k, r, best_c, best_s, best_d
      integer(int64) :: need
      logical :: ok

      fits = .false.
      call lay%init(spec%no, spec%nv, spec%nranks, fits)
      if (.not. fits) return
      fits = .false.
      best_c = 0
      best_s = 0
      best_d = 0
      sl_best = lay%dslab(0)
      do r = 1, spec%nranks - 1
         sl = lay%dslab(r)
         if (sl%ncol > sl_best%ncol) then
            best_c = r
            sl_best = sl
         end if
         if (lay%slab_elems(r) > lay%slab_elems(best_s)) best_s = r
         if (lay%diis_len(r) > lay%diis_len(best_d)) best_d = r
      end do
      cand = [0, spec%nranks - 1, best_c, best_s, best_d]
      do k = 1, size(cand)
         sp = spec
         sp%rank = cand(k)
         call rccsd_ledger_rank_need(sp, need, ok)
         if (.not. ok) return
         if (need > gross_bytes) return
      end do
      fits = .true.
   end function rccsd_ledger_fits

end module trc_rccsd_ledger
