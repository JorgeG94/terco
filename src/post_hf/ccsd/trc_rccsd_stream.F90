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
   public :: RCCSD_STREAM_ENV
   public :: trc_rccsd_stream_t

   character(len=*), parameter :: RCCSD_STREAM_ENV = "TERCO_RCCSD_VV_STREAM"
   real(dp), parameter :: STREAM_FREE_FRACTION = 0.25_dp

   type :: trc_rccsd_stream_t
      !! What `rccsd_stream_decide` settled. Plain values.
      logical :: on = .false.         !! the tiles of (vv|P) come from the host
      integer :: why = 0              !! 0 forced by the option, 1 forced by the environment, 2 auto (the memory),
                                      !! 3 auto (default), 4 auto (another rank's memory)
      integer(int64) :: vvp_bytes = 0  !! 8 v^2 naux
   end type trc_rccsd_stream_t

contains

   pure subroutine rccsd_stream_parse(word, mode, ok)
      !! `word` as a mode: on (1), off (-1) or auto (0); `ok` false for anything else. Case is ignored, blanks around it too.
      character(len=*), intent(in) :: word
      integer, intent(out) :: mode
      logical, intent(out) :: ok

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
      case default
         ok = .false.
      end select
   end subroutine rccsd_stream_parse

   subroutine rccsd_stream_from_env(mode, message)
      !! The mode TERCO_RCCSD_VV_STREAM asks for (0 when unset or empty). `message` is blank, or the reason the value is
      !! none of on, off, auto.
      integer, intent(out) :: mode
      character(len=*), intent(out) :: message

      character(len=64) :: value
      integer :: n, st
      logical :: ok

      mode = 0
      message = ""
      value = ""
      call get_environment_variable(RCCSD_STREAM_ENV, value, n, st)
      if (st /= 0 .or. n < 1) return
      if (n > len(value)) then
         message = RCCSD_STREAM_ENV//" is not on, off or auto"
         return
      end if
      if (len_trim(value) == 0) return
      call rccsd_stream_parse(value(1:n), mode, ok)
      if (.not. ok) then
         mode = 0
         message = RCCSD_STREAM_ENV//" is '"//trim(adjustl(value))//"': it must be on, off or auto"
      end if
   end subroutine rccsd_stream_from_env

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

   function rccsd_stream_describe(decided, tile_rows) result(text)
      !! The one log line of the decision: on or off, who decided, the size of (vv|P) and the rows of a tile
      type(trc_rccsd_stream_t), intent(in) :: decided
      integer, intent(in) :: tile_rows
      character(len=:), allocatable :: text

      character(len=80) :: who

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
      if (decided%on) then
         text = "  rccsd: (vv|P) stream on ("//trim(who)//"): "//to_string(real(decided%vvp_bytes, dp)/1.0e9_dp, "f0.3")// &
                " GB stays on the host, tiles of "//to_string(tile_rows)//" rows go to the device"
      else
         text = "  rccsd: (vv|P) stream off ("//trim(who)//"): "//to_string(real(decided%vvp_bytes, dp)/1.0e9_dp, "f0.3")// &
                " GB of (vv|P) is resident on the device"
      end if
   end function rccsd_stream_describe

end module trc_rccsd_stream
