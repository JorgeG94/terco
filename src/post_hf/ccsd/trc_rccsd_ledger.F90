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
   !! `t2own`, are an item), `newamps` and the
   !! DIIS history (trc_rccsd_diis, trc_rccsd_ddiis), which the run allocates before and after the update, and the host array
   !! `red` of the partial sums.
   !!
   !! TAU is the rank's own slab (o^2 v ncol): every reader of a rank reads its own virtuals in the last index, and the visiting
   !! panels of the owned ladder (o^2 v c_tile, `ls panel`) are formed on the fly from t2 and t1.
   !!
   !! THE INTEGRAL SLABS. With `spec%ints_own` (the integral build made `ovov` and `oovv` as the rank's own columns,
   !! `own_cols`) the two slabs, o^2 v ncol each, are items too (`ints ovov`, `ints oovv`, `early`): the build allocated them
   !! BEFORE the update, so the free memory the update's fit check reads has them already taken, and `total` (what the check
   !! compares with the free bytes) leaves them out; `early` is their sum. No o^2 v^2 array is held on the route: the
   !! (ov|ov) the ring rows need for every d is formed from b_ov in panels of the batch (trc_rccsd_w, `amplitude_rows`) inside
   !! `rows f1` (the intermediate it shares with n1p).
   !!
   !! WHAT IS STILL WHOLE (the next steps remove them): the o^3 v arrays (`scr%lam`, `lamp`) and the integral block ooov.
   !! The whole t2, the transfer staging and the whole DIIS vector are not allocated on the route.
   !!
   !! A rank without columns holds neither the raw rows nor their dressed copy (`vv rows`, `ls bown`).
   !! The first rank and a follower differ in two entries: the first rank holds Woooo (o^4) where a follower holds its partial
   !! Woooo (o^4) and the partial T1 terms (o v). The ladder's scratch is the owned form's (trc_rccsd_ladder,
   !! `rccsd_ladder_owned_sizes`), planned from the sizes and the options alone, not from the free memory.
   use pic_types, only: int64
   use trc_rccsd_layout, only: trc_rccsd_layout_t, trc_rccsd_dslab_t
   use trc_rccsd_exch, only: rccsd_exch_buffer_lengths
   use trc_rccsd_ladder, only: trc_rccsd_ladder_options_t, rccsd_ladder_owned_sizes, RCCSD_OWNED_NSIZE, RCCSD_OWNED_NAMES
   use trc_rccsd_w, only: rccsd_w_wring_rows_sizes
   implicit none
   private

   integer, parameter, public :: RCCSD_LEDGER_MAX = 40  !! the most items `rccsd_slab_ledger` returns

   type, public :: trc_rccsd_ledger_item_t
      character(len=16) :: name = ""   !! the array, as the update names it
      integer(int64) :: bytes = 0      !! its device bytes
      logical :: early = .false.       !! allocated by the integral build, before the update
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
      integer(int64) :: early = 0       !! the sum of the items the integral build allocated before it (`ints ovov`, `ints oovv`)
      integer :: c_tile = 0             !! the owned ladder's plan: rows c per tile
      integer :: d_batch = 0            !! and virtuals d per pass
      logical :: ok = .false.           !! false when the virtuals cannot be split over that many ranks (nothing else is set)
   end type trc_rccsd_ledger_t

   public :: rccsd_ledger_slab

contains

   pure subroutine rccsd_ledger_slab(spec, led)
      !! The items of rank `spec%rank` of `spec%nranks` for `spec%ladder`'s options, in `led`
      type(trc_rccsd_ledger_spec_t), intent(in) :: spec
      type(trc_rccsd_ledger_t), intent(out) :: led

      type(trc_rccsd_layout_t) :: lay
      type(trc_rccsd_dslab_t) :: sl
      integer(int64) :: o, v, o2, o3, nc, ovn, nov, nsub, nblk, nf1, nr, np1, np2, nvis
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
      ovn = o*v*naux
      nov = o*v
      call rccsd_ladder_owned_sizes(no, nv, naux, int(nc), spec%ladder, c, d, ns)
      led%c_tile = c
      led%d_batch = d
      ! the partial sums' scratch (trc_rccsd_inter, `scratch_init`): lov and lq hold the own columns
      if (spec%ints_own) then
         call add_item(led, "ints ovov", o2*v*nc, early=.true.)
         call add_item(led, "ints oovv", o2*v*nc, early=.true.)
      end if
      call add_item(led, "scr lov", o2*v*nc)
      call add_item(led, "scr part", 2_int64*nov)
      call add_item(led, "scr lq", o2*v*nc)
      call add_item(led, "scr pack1", o2*v*nc)
      call add_item(led, "scr n1p", ovn)
      call add_item(led, "scr lam", o3*v)
      call add_item(led, "scr n1", ovn)
      call add_item(led, "scr bovp", ovn)
      call add_item(led, "scr u", int(naux, int64))
      call add_item(led, "lamp", o3*v)
      call add_item(led, "sm1", o3*max(nc, merge(1_int64, 0_int64, lead)))
      if (lead) then
         call add_item(led, "woooo", o2*o2)
      else
         call add_item(led, "wbuf", o2*o2)
         call add_item(led, "t1buf", nov)
      end if
      ! the result slab of the ladder type: S^T and the DIIS step, then da and xa of the rows
      call add_item(led, "lad h", o2*v*2_int64*nc)
      do k = 1, RCCSD_OWNED_NSIZE
         call add_item(led, "ls "//trim(RCCSD_OWNED_NAMES(k)), ns(k))
      end do
      if (nc > 0) call add_item(led, "ls bown", v*nc*naux)
      call add_item(led, "inter tau", o2*v*nc)
      call add_item(led, "inter small", 2_int64*o2 + 2_int64*v*v + nov)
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
      if (nc > 0) call add_item(led, "vv rows", v*nc*naux)
      if (nc > 0) then
         call rccsd_w_wring_rows_sizes(no, nv, naux, int(nc), nf1, nr, np1, np2)
         if (nf1 > ovn) call add_item(led, "rows f1", nf1)
         if (np2 > ovn) call add_item(led, "rows p2", np2)
      end if
   end subroutine rccsd_ledger_slab

   pure subroutine add_item(led, name, elements, early)
      !! One more item: `elements` doubles under `name`; `early` ones are in `led%early`, not in `led%total`
      type(trc_rccsd_ledger_t), intent(inout) :: led
      character(len=*), intent(in) :: name
      integer(int64), intent(in) :: elements
      logical, intent(in), optional :: early

      led%n = led%n + 1
      led%items(led%n)%name = name
      led%items(led%n)%bytes = 8_int64*elements
      if (present(early)) led%items(led%n)%early = early
      if (led%items(led%n)%early) then
         led%early = led%early + led%items(led%n)%bytes
      else
         led%total = led%total + led%items(led%n)%bytes
      end if
   end subroutine add_item

end module trc_rccsd_ledger
