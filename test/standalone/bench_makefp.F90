program bench_makefp
   !! Wall time of a whole fragment potential (trc_makefp_run), stage by stage, for one molecule or for many in one
   !! process. Every molecule is taken from its geometry to its potential and everything is released again, `repeats`
   !! times round the list, after one round that is not counted. So a list of one shows the time of a molecule, and a
   !! list of many what a fragmentation run pays: device arrays of changing sizes, made and dropped.
   !!
   !! Usage: bench_makefp basis.json aux.json|none repeats molecule.xyz [molecule.xyz ...]
   !!
   !! aux.json: a density-fitted SCF and response over that auxiliary basis; none: exact integrals, the SCF's integral
   !! engine lent to the response. Bases are loaded Cartesian, molecules are neutral and closed-shell. All kernels carry
   !! NVTX ranges "makefp: <stage>" for nsys.
   !!
   !! Prints per molecule the mean and best time of the set-up (basis, device memory, release), the SCF and the potential,
   !! and the mean of each stage with its share; then the totals per round, and the share of the potential's time that
   !! is not a stage's own work ("fixed": checks, shared data, collect, outside stages). The static polarizability and
   !! the first screening misfit are numbers to compare between builds.
   use pic_types, only: dp
   use pic_strings, only: to_string
   use pic_logger, only: global_logger
   use pic_timer, only: timer_type
   use trc_api, only: trc_basis_t, trc_pairlist_t, trc_bind_device
   use trc_basis_json, only: trc_basis_from_json
   use trc_error, only: error_t
   use trc_linalg, only: trc_linalg_t
   use trc_makefp, only: trc_makefp_options_t, trc_makefp_t, trc_makefp_run, MAKEFP_N_STAGE, MAKEFP_STAGES
   use trc_scf_context, only: trc_pair_eri_cache_t
   use trc_scf_df, only: df_jk_t
   use trc_scf_driver, only: trc_scf_options_t, trc_scf_result_t, trc_scf_run
   use trc_test_basis, only: read_xyz
   implicit none

   integer, parameter :: T_SETUP = 1, T_SCF = 2, T_POTENTIAL = 3
   character(len=512) :: bas_path, aux_path, arg
   character(len=512), allocatable :: xyz_path(:)
   character(len=160) :: line
   real(dp), allocatable :: mean(:, :), best(:, :), stage(:, :), alpha(:), misfit(:)
   integer, allocatable :: nao(:)
   real(dp) :: t(3), fixed
   type(trc_makefp_t) :: pot
   integer :: repeats, n, k, m, j, dev

   if (command_argument_count() < 4) then
      call global_logger%error("usage: bench_makefp basis.json aux.json|none repeats molecule.xyz [molecule.xyz ...]")
      error stop 2
   end if
   call get_command_argument(1, bas_path)
   call get_command_argument(2, aux_path)
   call get_command_argument(3, arg)
   read (arg, *) repeats
   repeats = max(repeats, 1)
   n = command_argument_count() - 3
   allocate (xyz_path(n), mean(3, n), best(3, n), stage(MAKEFP_N_STAGE + 1, n), alpha(n), misfit(n), nao(n))
   do m = 1, n
      call get_command_argument(m + 3, xyz_path(m))
   end do
   mean = 0.0_dp
   best = huge(1.0_dp)
   stage = 0.0_dp

   dev = trc_bind_device(0)
   do k = 0, repeats
      do m = 1, n
         call one_molecule(trim(xyz_path(m)), t, pot, nao(m))
         if (k == 0) cycle   ! warm-up: kernels loaded, memory pools filled
         mean(:, m) = mean(:, m) + t/real(repeats, dp)
         best(:, m) = min(best(:, m), t)
         stage(:MAKEFP_N_STAGE, m) = stage(:MAKEFP_N_STAGE, m) + pot%stage_seconds/real(repeats, dp)
         stage(MAKEFP_N_STAGE + 1, m) = stage(MAKEFP_N_STAGE + 1, m) + &
                                        (pot%seconds - sum(pot%stage_seconds))/real(repeats, dp)
         alpha(m) = 0.0_dp
         do j = 1, 3
            alpha(m) = alpha(m) + sum(pot%static_pol(j, j, :))/3.0_dp
         end do
         misfit(m) = pot%screen_rms(1)
      end do
   end do

   do m = 1, n
      call global_logger%info("bench_makefp: "//trim(xyz_path(m))//", "//to_string(nao(m))//" functions, "// &
                              to_string(repeats)//" runs; static polarizability "//to_string(alpha(m), "f12.6")// &
                              " a0^3, misfit "//to_string(misfit(m), "f10.6")//" kcal/mol")
      write (line, "(3(a,f10.3,a,f10.3))") "   ms mean/best: set-up ", 1.0e3_dp*mean(T_SETUP, m), "/", &
         1.0e3_dp*best(T_SETUP, m), ", SCF ", 1.0e3_dp*mean(T_SCF, m), "/", 1.0e3_dp*best(T_SCF, m), &
         ", potential ", 1.0e3_dp*mean(T_POTENTIAL, m), "/", 1.0e3_dp*best(T_POTENTIAL, m)
      call global_logger%performance(trim(line))
      do j = 1, MAKEFP_N_STAGE
         call row(MAKEFP_STAGES(j), stage(j, m), mean(T_POTENTIAL, m))
      end do
      call row("outside stages  ", stage(MAKEFP_N_STAGE + 1, m), mean(T_POTENTIAL, m))
   end do
   fixed = sum(stage(1:2, :)) + sum(stage(MAKEFP_N_STAGE:, :))
   call global_logger%performance("bench_makefp: one round of "//to_string(n)//" molecule(s), means")
   call row("set-up          ", sum(mean(T_SETUP, :)), sum(mean))
   call row("SCF             ", sum(mean(T_SCF, :)), sum(mean))
   call row("potential       ", sum(mean(T_POTENTIAL, :)), sum(mean))
   call row("  of it fixed   ", fixed, sum(mean(T_POTENTIAL, :)))

contains

   subroutine row(name, seconds, whole)
      character(len=*), intent(in) :: name
      real(dp), intent(in) :: seconds, whole
      write (line, "(3x,a16,f12.3,a,f6.1,a)") name, 1.0e3_dp*seconds, " ms", 100.0_dp*seconds/whole, " %"
      call global_logger%performance(trim(line))
   end subroutine row

   subroutine one_molecule(xyz, times, potential, functions)
      !! From a geometry to its potential; nothing is left on the device.
      character(len=*), intent(in) :: xyz
      real(dp), intent(out) :: times(3)
      type(trc_makefp_t), intent(out) :: potential
      integer, intent(out) :: functions
      type(trc_basis_t) :: bas, aux
      type(trc_pairlist_t) :: pl
      type(trc_linalg_t) :: la
      type(df_jk_t) :: dfjk
      type(trc_pair_eri_cache_t) :: cache
      type(trc_scf_options_t) :: sopts
      type(trc_scf_result_t) :: scf
      type(trc_makefp_options_t) :: opts
      type(error_t) :: err
      type(timer_type) :: clock, scf_clock
      integer, allocatable :: z(:)
      real(dp), allocatable :: r(:, :)
      integer :: natm, nocc

      call read_xyz(xyz, natm, z, r)
      nocc = sum(z)/2
      sopts%df = trim(aux_path) /= "none"
      sopts%conv_energy = 1.0e-9_dp
      sopts%conv_density = 1.0e-7_dp
      sopts%max_iteration = 200
      call clock%start()
      call trc_basis_from_json(trim(bas_path), natm, z, r, bas, err, force_cart=.true.)
      call stop_on(err)
      call bas%to_device()
      call la%init(bas%nao)
      functions = bas%nao
      if (sopts%df) then
         call trc_basis_from_json(trim(aux_path), natm, z, r, aux, err, force_cart=.true.)
         call stop_on(err)
         call aux%to_device()
         call pl%build(bas, 1.0e-12_dp)
         call pl%to_device()
         call dfjk%setup(bas, aux, pl, la, err, nocc_hint=nocc)
         call stop_on(err)
      end if
      call scf_clock%start()
      if (sopts%df) then
         call trc_scf_run(bas, nocc, nocc, sopts, scf, la=la, scf_dfjk=dfjk)
      else
         call trc_scf_run(bas, nocc, nocc, sopts, scf, la=la, pair_eri_cache=cache)
      end if
      call scf_clock%stop()
      times(T_SCF) = scf_clock%get_elapsed_time()
      if (sopts%df) then
         call trc_makefp_run(bas, la, scf, nocc, sopts, opts, potential, dfjk=dfjk)
      else
         call trc_makefp_run(bas, la, scf, nocc, sopts, opts, potential, pair_eri_cache=cache)
      end if
      call stop_on(potential%err)
      times(T_POTENTIAL) = potential%seconds
      call cache%release()
      if (sopts%df) then
         call dfjk%release()
         call pl%release()
         call aux%release()
      end if
      call la%release()
      call bas%release()
      call clock%stop()
      times(T_SETUP) = clock%get_elapsed_time() - times(T_SCF) - times(T_POTENTIAL)
   end subroutine one_molecule

   subroutine stop_on(err)
      type(error_t), intent(in) :: err
      if (.not. err%has_error()) return
      call global_logger%error("bench_makefp: "//err%get_message())
      error stop 1
   end subroutine stop_on

end program bench_makefp
