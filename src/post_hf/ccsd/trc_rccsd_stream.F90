module trc_rccsd_stream
   !! Whether the RI-CCSD ladder streams the fitted (vv|P) from the host (`opts%vv_stream`, the environment, auto), decided
   !! before the integrals are built.
   !!
   !! The tile source of the half-form ladder is either the device array `ints%b_vv` (resident) or the host copy, gathered
   !! a tile at a time and sent with `update device` (stream: `ls%vv_source` of trc_rccsd_ladder). The choice has to be made
   !! before the build and be the same on every rank: a rank that streamed while another gathered on its device would
   !! not break anything, but the ranks would size different plans and the run would no longer be one run.
   !!
   !! MODE is the integer of the option: 0 auto, 1 on, -1 off. The environment variable TERCO_RCCSD_VV_STREAM
   !! (`on`, `off` or `auto`, also 1, 0, yes, no, true, false, in any case) stands in for an option left on auto and
   !! never overrides an explicit one; a value that is none of them is an error, whatever the option says.
   !! AUTO streams when (vv|P), 8 v^2 naux bytes, is more than STREAM_FREE_FRACTION of the free device memory; the host
   !! build, which has no device memory to be short of, never streams unless forced (its free memory is unknown, -1,
   !! unless a test caps it).
   use pic_types, only: dp, int64
   use pic_strings, only: to_string
   implicit none
   private

   public :: rccsd_stream_parse, rccsd_stream_from_env, rccsd_stream_decide, rccsd_stream_describe
   public :: rccsd_stream_shared_from_env, rccsd_stream_describe_store, rccsd_stream_tstore_from_env
   public :: RCCSD_STREAM_ENV, RCCSD_SHARED_ENV, RCCSD_TSTORE_ENV
   public :: trc_rccsd_stream_t

   character(len=*), parameter :: RCCSD_STREAM_ENV = "TERCO_RCCSD_VV_STREAM"
   character(len=*), parameter :: RCCSD_SHARED_ENV = "TERCO_RCCSD_VV_SHARED"
   !! the same words as the stream's, for the one host copy per node (`opts%vv_shared`, trc_rccsd_vvstore)
   character(len=*), parameter :: RCCSD_TSTORE_ENV = "TERCO_RCCSD_T_STORE"
   !! the same words again: on makes the occupied-driven (T) read t2 from the node's amplitude store (trc_rccsd_t2store); auto and
   !! unset are off
   real(dp), parameter :: STREAM_FREE_FRACTION = 0.25_dp

   type :: trc_rccsd_stream_t
      !! What `rccsd_stream_decide` settled. Plain values.
      logical :: on = .false.         !! the tiles of (vv|P) come from the host
      integer :: why = 0              !! 0 forced by the option, 1 forced by the environment, 2 auto (the memory),
                                      !! 3 auto (default), 4 auto (another rank's memory)
      integer(int64) :: vvp_bytes = 0  !! 8 v^2 naux
      logical :: form_auto = .false.   !! the stream turned an AUTO ladder form into the half one (`stream_apply` of the driver)
      logical :: fits = .true.         !! (vv|P) fits on the device of every rank (agreed before the setups)
      logical :: host_fits = .true.
      !! the hosts hold what a whole device copy of (vv|P) costs them: a private host copy per rank of the node, and the node's
      !! window as well where one is open while they are made (agreed over the run, `shared_decide` of the driver)
      logical :: shared = .false.      !! the host copy of (vv|P) is the node's one window (`shared_decide` of the driver)
      logical :: split = .false.       !! with `shared`: each node's window holds only its part of the rows
   end type trc_rccsd_stream_t

contains

   pure subroutine rccsd_stream_parse(word, mode, ok, split_word)
      !! `word` as a mode: on (1), off (-1) or auto (0); `ok` false for anything else. Case is ignored, blanks around it too.
      !! With `split_word` true the word split is one more mode (2).
      character(len=*), intent(in) :: word
      integer, intent(out) :: mode
      logical, intent(out) :: ok
      logical, intent(in), optional :: split_word

      character(len=8) :: low
      integer :: i, c

      mode = 0
      ok = .false.
      if (len_trim(adjustl(word)) > len(low)) return
      low = adjustl(word)
      do i = 1, len(low)
         c = iachar(low(i:i))
         if (c >= iachar("A") .and. c <= iachar("Z")) low(i:i) = achar(c + 32)
      end do
      ok = .true.
      select case (trim(low))
      case ("on", "1", "yes", "true")
         mode = 1
      case ("off", "0", "no", "false")
         mode = -1
      case ("auto")
         mode = 0
      case ("split")
         mode = 2
         ok = .false.
         if (present(split_word)) ok = split_word
         if (.not. ok) mode = 0
      case default
         ok = .false.
      end select
   end subroutine rccsd_stream_parse

   subroutine rccsd_stream_from_env(mode, message)
      !! The mode TERCO_RCCSD_VV_STREAM asks for (0 when unset or empty). `message` is blank, or the reason the value is
      !! none of on, off, auto.
      integer, intent(out) :: mode
      character(len=*), intent(out) :: message

      call read_mode_env(RCCSD_STREAM_ENV, mode, message)
   end subroutine rccsd_stream_from_env

   subroutine rccsd_stream_shared_from_env(mode, message)
      !! As `rccsd_stream_from_env` for TERCO_RCCSD_VV_SHARED, the mode of the one host copy of (vv|P) per node, which has one
      !! more word: split (2), the copy divided over the nodes
      integer, intent(out) :: mode
      character(len=*), intent(out) :: message

      call read_mode_env(RCCSD_SHARED_ENV, mode, message, split_word=.true.)
   end subroutine rccsd_stream_shared_from_env

   subroutine rccsd_stream_tstore_from_env(mode, message)
      !! As `rccsd_stream_from_env` for TERCO_RCCSD_T_STORE: 1 asks for the store-fed occupied-driven (T), 0 and -1 (unset, auto,
      !! off) do not
      integer, intent(out) :: mode
      character(len=*), intent(out) :: message

      call read_mode_env(RCCSD_TSTORE_ENV, mode, message)
   end subroutine rccsd_stream_tstore_from_env

   subroutine read_mode_env(name, mode, message, split_word)
      !! The mode the environment variable `name` asks for: on (1), off (-1) or auto (0, also when it is unset or empty);
      !! `message` is blank, or says why the value is none of them
      character(len=*), intent(in) :: name
      integer, intent(out) :: mode
      character(len=*), intent(out) :: message
      logical, intent(in), optional :: split_word  !! the variable also takes the word split (2)

      character(len=64) :: value
      character(len=24) :: words
      integer :: n, st
      logical :: ok, two

      mode = 0
      message = ""
      value = ""
      two = .false.
      if (present(split_word)) two = split_word
      words = "on, off or auto"
      if (two) words = "on, off, split or auto"
      call get_environment_variable(name, value, n, st)
      ! st -1: the value is longer than the buffer and was cut: never read it as a shorter word
      if (st == -1 .or. n > len(value)) then
         message = name//" is longer than any value it takes: it must be "//trim(words)
         return
      end if
      if (st /= 0 .or. n < 1) return
      if (len_trim(value) == 0) return
      call rccsd_stream_parse(value(1:n), mode, ok, split_word)
      if (.not. ok) then
         mode = 0
         message = name//" is '"//trim(adjustl(value))//"': it must be "//trim(words)
      end if
   end subroutine read_mode_env

   pure subroutine rccsd_stream_decide(requested, env_mode, nv, naux, free_bytes, explicit_form, decided)
      !! The decision on this rank. `requested` is `opts%vv_stream`, `env_mode` the environment's (both 0 auto, 1 on, -1
      !! off), `free_bytes` the free device memory (zero or less: unknown). `explicit_form` is true when the caller
      !! forced the assembled or the direct ladder, which need (vv|P) whole on the device: AUTO then keeps the stream off
      !! (the form the caller asked for wins), while a forced stream is the caller's refusal to make.
      integer, intent(in) :: requested, env_mode, nv, naux
      integer(int64), intent(in) :: free_bytes
      logical, intent(in) :: explicit_form
      type(trc_rccsd_stream_t), intent(out) :: decided

      integer :: mode

      decided%vvp_bytes = 8_int64*nv*nv*naux
      mode = requested
      decided%why = 0
      if (mode == 0 .and. env_mode /= 0) then
         mode = env_mode
         decided%why = 1
      end if
      if (mode /= 0) then
         decided%on = mode > 0
         return
      end if
      decided%why = 3
      decided%on = .false.
      if (explicit_form .or. free_bytes <= 0) return
      if (real(decided%vvp_bytes, dp) > STREAM_FREE_FRACTION*real(free_bytes, dp)) then
         decided%on = .true.
         decided%why = 2
      end if
   end subroutine rccsd_stream_decide

   subroutine rccsd_stream_describe(decided, tile_rows, resident, text)
      !! The one log line of the decision into the fixed-length `text` (no deferred-length result): on or off, who decided,
      !! the size of (vv|P) and the rows of a tile. `resident`: the decision is on but the whole array is mapped and the
      !! ladder reads it there (one rank, an automatic decision)
      type(trc_rccsd_stream_t), intent(in) :: decided
      integer, intent(in) :: tile_rows
      logical, intent(in) :: resident
      character(len=*), intent(out) :: text

      character(len=80) :: who
      character(len=16) :: gb, rows

      select case (decided%why)
      case (0)
         who = "forced by the option"
      case (1)
         who = "forced by "//RCCSD_STREAM_ENV
      case (2)
         who = "auto: (vv|P) is more than a quarter of the free device memory"
      case (4)
         who = "auto: (vv|P) is more than a quarter of another rank's free device memory"
      case default
         who = "auto"
      end select
      gb = to_string(real(decided%vvp_bytes, dp)/1.0e9_dp, "f0.3")
      rows = to_string(tile_rows)
      if (decided%on .and. resident) then
         text = "  rccsd: (vv|P) stream on ("//trim(who)//"): "//trim(gb)//" GB of (vv|P) is mapped on the device and the "// &
                "ladder reads it there (one rank has no slab form to free it)"
      else if (decided%on) then
         text = "  rccsd: (vv|P) stream on ("//trim(who)//"): "//trim(gb)//" GB stays on the host, tiles of "// &
                trim(rows)//" rows go to the device"
      else
         text = "  rccsd: (vv|P) stream off ("//trim(who)//"): "//trim(gb)//" GB of (vv|P) is resident on the device"
      end if
   end subroutine rccsd_stream_describe

   subroutine rccsd_stream_describe_store(shared, bytes, node_size, text, nodes, node_bytes)
      !! The one log line of where the host (vv|P) lives, into the fixed-length `text`: one window per node, owned by its
      !! first rank and mapped by all `node_size` of them, or a private copy on the host of every rank. `nodes` above 1: the
      !! store is split over them and this node's window holds `node_bytes`
      logical, intent(in) :: shared
      integer(int64), intent(in) :: bytes
      integer, intent(in) :: node_size
      character(len=*), intent(out) :: text
      integer, intent(in), optional :: nodes
      integer(int64), intent(in), optional :: node_bytes

      character(len=16) :: gb

      gb = to_string(real(bytes, dp)/1.0e9_dp, "f0.3")
      if (present(nodes) .and. present(node_bytes)) then
         if (shared .and. nodes > 1) then
            text = "  rccsd: (vv|P) split: "//trim(gb)//" GB over "//trim(to_string(nodes))//" nodes, "// &
                   trim(to_string(real(node_bytes, dp)/1.0e9_dp, "f0.3"))//" GB in the window of this one ("// &
                   trim(to_string(node_size))//" ranks), the other rows by MPI_Get"
            return
         end if
      end if
      if (shared) then
         text = "  rccsd: (vv|P) shared: "//trim(gb)//" GB in one MPI shared-memory window per node, mapped by the "// &
                trim(to_string(node_size))//" ranks of this node (node rank 0 owns it)"
      else
         text = "  rccsd: (vv|P) private: "//trim(gb)//" GB on the host of each rank"
      end if
   end subroutine rccsd_stream_describe_store

end module trc_rccsd_stream
