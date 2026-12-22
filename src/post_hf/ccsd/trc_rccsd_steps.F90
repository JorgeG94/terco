module trc_rccsd_steps
   !!
   !! The steps of an RI-CCSD run as the driver's step table counts them, and the helpers every stage
   !! shares: indices and names, the flop count of a (batched) GEMM, and `rccsd_steps_open` /
   !! `rccsd_steps_close`, which bracket a stage as RI-MP2 does (device sync, clock, NVTX range) and do
   !! nothing without a table. Over ranks the table adds RCCSD_ST_BCAST, _WAIT and _REDUCE (the
   !! distributed ladder's cost; zero on one rank, not printed).
   !!
   !! The rows from RCCSD_ST_METRIC to RCCSD_ST_BLOCKS sit inside RCCSD_ST_INTEGRALS and are its pieces, so
   !! they do not sum to it. Every other row is a stage of one iteration, summed over iterations.
   !!
   !! Since the partial sums of the intermediates (trc_rccsd_update, PARTIAL SUMS) the rows of the stages hold each
   !! rank's own part of Foo, Fvv, Fov, Woooo, the T1 tau terms and the ladder's Y, and the first rank's counts are its part.
   !!
   !! Flops are 2 m n k per GEMM (triangular solves and Cholesky included, batched counts multiplied in).
   !! Kernel-only work (packs, denominators, base kernels, energy, DIIS) has time but no count, so a mixed
   !! stage shows a rate below the GEMM rate. The ladder and T2 rings are nearly pure GEMM. Integral
   !! kernels and the Cartesian-to-spherical GEMMs are not counted. Counts come from the stage modules'
   !! own functions (rccsd_inter_flops, rccsd_ladder_flops, ...).
   !!
   use pic_types, only: dp, int64
   use pic_timer, only: timer_type
   use trc_linalg, only: trc_linalg_t
   use trc_step_table, only: step_table_t
   implicit none
   private

   integer, parameter, public :: RCCSD_ST_INTEGRALS = 1  !! the whole `ints%build`
   integer, parameter, public :: RCCSD_ST_METRIC = 2     !! (P|Q) and its conversion to the spherical auxiliary basis
   integer, parameter, public :: RCCSD_ST_CHOLESKY = 3   !! the Cholesky factor of the metric
   integer, parameter, public :: RCCSD_ST_3C = 4         !! (mu nu|P), with its conversion to the spherical space
   integer, parameter, public :: RCCSD_ST_HALF = 5       !! the half transform and the three MO transforms per auxiliary block
   integer, parameter, public :: RCCSD_ST_TRSM = 6       !! B = X L^-T
   integer, parameter, public :: RCCSD_ST_BLOCKS = 7     !! the four blocks (oo|oo), (oo|ov), (oo|vv), (ov|ov) from B
   integer, parameter, public :: RCCSD_ST_INTER = 8      !! tau and the one-particle intermediates
   integer, parameter, public :: RCCSD_ST_W = 9          !! Woooo, Wvoov, Wvovo
   integer, parameter, public :: RCCSD_ST_LADDER = 10    !! the particle ladder; its name says the form that ran
   integer, parameter, public :: RCCSD_ST_DRESSING = 11  !! the t1 dressing of the ladder
   integer, parameter, public :: RCCSD_ST_T1 = 12        !! the T1 equation
   integer, parameter, public :: RCCSD_ST_T2 = 13        !! the T2 equation without its three ring terms
   integer, parameter, public :: RCCSD_ST_RING = 14      !! the three ring terms of the T2 equation
   integer, parameter, public :: RCCSD_ST_DIIS = 15      !! the step measure, the history and the extrapolation
   integer, parameter, public :: RCCSD_ST_ENERGY = 16    !! the energy of the new amplitudes
   integer, parameter, public :: RCCSD_NSTEP = 16
   integer, parameter, public :: RCCSD_ST_BCAST = 17     !! several ranks only: the amplitudes to the other ranks, once an iteration
   !! (with the communication of the distributed DIIS, trc_rccsd_ddiis)
   integer, parameter, public :: RCCSD_ST_WAIT = 18      !! several ranks only: the ranks arriving at the end of the ladder's passes
   integer, parameter, public :: RCCSD_ST_REDUCE = 19    !! several ranks only: the partial ladders to the first rank, and the
   !! allreduces of the partial sums of the intermediates, the T1 terms and the energy (trc_rccsd_update, PARTIAL SUMS)
   integer, parameter, public :: RCCSD_NSTEP_MULTI = 19  !! rows of the table of a run over several ranks
   integer, parameter, public :: RCCSD_NAME_LEN = 24     !! the step table's name width

   character(len=RCCSD_NAME_LEN), parameter, public :: RCCSD_STEP_NAME(RCCSD_NSTEP) = [character(len=RCCSD_NAME_LEN) :: &
      "integrals", "  metric", "  cholesky", "  3-index integrals", "  half transform", "  B = X L^-T", "  four blocks", &
      "tau, intermediates", "W intermediates", "ladder", "ladder dressing", "T1 equation", "T2 equation", &
      "T2 ring terms", "DIIS", "energy"]

   character(len=RCCSD_NAME_LEN), parameter, public :: RCCSD_MULTI_STEP_NAME(RCCSD_NSTEP_MULTI) = &
      [character(len=RCCSD_NAME_LEN) :: RCCSD_STEP_NAME, "amplitudes to ranks", "ladder wait (idle)", "sums over ranks"]
   !! the rows of a run over several ranks: the single-rank ones, then the two transfers of an iteration (the amplitudes
   !! from the first rank to each other, the partial ladders from each other rank to the first; point to point, packed
   !! when pair-symmetric, bytes counted on the first rank) and the idle time at the ladder's barrier, which is where a
   !! share too large or too small for its rank shows

   public :: rccsd_steps_gemm_flops, rccsd_steps_trsm_flops, rccsd_steps_potrf_flops, rccsd_steps_open, rccsd_steps_close

contains

   pure function rccsd_steps_gemm_flops(m, n, k, count) result(flops)
      !! 2 m n k for each of `count` GEMMs of one shape; 0 when any extent is below one
      integer, intent(in) :: m, n, k
      integer, intent(in), optional :: count
      integer(int64) :: flops

      integer :: c

      c = 1
      if (present(count)) c = count
      flops = 0_int64
      if (m < 1 .or. n < 1 .or. k < 1 .or. c < 1) return
      flops = 2_int64*m*n*k*c
   end function rccsd_steps_gemm_flops

   pure function rccsd_steps_trsm_flops(m, n) result(flops)
      !! A triangular solve of an m by n block against an n by n factor: m n^2, as RI-MP2 counts it
      integer, intent(in) :: m, n
      integer(int64) :: flops

      flops = int(m, int64)*n*n
   end function rccsd_steps_trsm_flops

   pure function rccsd_steps_potrf_flops(n) result(flops)
      !! The Cholesky factorisation of an n by n matrix: n^3/3, as RI-MP2 counts it
      integer, intent(in) :: n
      integer(int64) :: flops

      flops = int(n, int64)**3/3
   end function rccsd_steps_potrf_flops

   subroutine rccsd_steps_open(stab, la, k, tc)
      !! Opens step `k` of `stab` (device sync, clock, NVTX range); nothing when there is no table
      type(step_table_t), intent(in), optional :: stab
      type(trc_linalg_t), intent(in) :: la
      integer, intent(in) :: k
      type(timer_type), intent(out) :: tc

      if (present(stab)) call stab%step_on(la, k, tc)
   end subroutine rccsd_steps_open

   subroutine rccsd_steps_close(stab, la, k, tc, flops)
      !! Closes step `k` after the same sync and adds the `flops` its stage executed; nothing when there is no table
      type(step_table_t), intent(inout), optional :: stab
      type(trc_linalg_t), intent(in) :: la
      integer, intent(in) :: k
      type(timer_type), intent(in) :: tc
      integer(int64), intent(in), optional :: flops

      if (.not. present(stab)) return
      call stab%step_off(la, k, tc)
      if (present(flops)) call stab%add_flop(k, flops)
   end subroutine rccsd_steps_close

end module trc_rccsd_steps
