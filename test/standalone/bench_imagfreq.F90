program bench_imagfreq
   !! Wall time of the static and imaginary-frequency polarizabilities (trc_imagfreq_solve) of one molecule: an
   !! RHF SCF, one warm-up solve, then `repeats` timed solves. Prints the best and mean time, the step table of
   !! the last solve, and numbers to compare between builds or routes: the static dipole polarizability, the trace of
   !! the static quadrupole block, and the isotropic C6 of the molecule with itself.
   !!
   !! Usage: bench_imagfreq molecule.xyz basis.json [aux.json|none] [repeats] [host_max_pairs]
   !!
   !! aux.json: a density-fitted SCF and response over that auxiliary basis; none (the default): exact integrals.
   !! repeats: 5 by default. host_max_pairs: the option of that name, 0 (the default) keeps the matrix algebra on
   !! the device; a value of at least nocc*nvir runs it in host LAPACK, so the two can be timed against each other.
   !! Bases are loaded Cartesian. The binary is in the build tree's test/standalone.
   use pic_types, only: dp
   use pic_strings, only: to_string
   use pic_logger, only: global_logger
   use pic_timer, only: timer_type
   use trc_api, only: trc_basis_t, trc_pairlist_t, trc_bind_device
   use trc_basis_json, only: trc_basis_from_json
   use trc_constants, only: PI
   use trc_error, only: error_t
   use trc_imagfreq, only: trc_imagfreq_options_t, trc_imagfreq_result_t, trc_imagfreq_solve
   use trc_linalg, only: trc_linalg_t
   use trc_scf_df, only: df_jk_t
   use trc_scf_driver, only: trc_scf_options_t, trc_scf_result_t, trc_scf_run
   use trc_test_basis, only: read_xyz
   implicit none

   character(len=256) :: xyz_path, bas_path, aux_path, arg
   integer :: repeats, host_max, natm, nocc, dev, k, f
   integer, allocatable :: zint(:)
   real(dp), allocatable :: at_r(:, :), t(:)
   real(dp) :: iso, c6
   type(trc_basis_t) :: bas, aux
   type(trc_pairlist_t) :: pl
   type(trc_linalg_t) :: la
   type(df_jk_t) :: dfjk
   type(trc_scf_options_t) :: sopts
   type(trc_scf_result_t) :: scf
   type(trc_imagfreq_options_t) :: opts
   type(trc_imagfreq_result_t) :: res
   type(error_t) :: err
   type(timer_type) :: tm

   if (command_argument_count() < 2) then
      call global_logger%error("usage: bench_imagfreq molecule.xyz basis.json [aux.json|none] [repeats] [host_max_pairs]")
      error stop 2
   end if
   call get_command_argument(1, xyz_path)
   call get_command_argument(2, bas_path)
   aux_path = "none"
   if (command_argument_count() >= 3) call get_command_argument(3, aux_path)
   repeats = 5
   if (command_argument_count() >= 4) then
      call get_command_argument(4, arg)
      read (arg, *) repeats
   end if
   repeats = max(repeats, 1)
   host_max = 0
   if (command_argument_count() >= 5) then
      call get_command_argument(5, arg)
      read (arg, *) host_max
   end if

   dev = trc_bind_device(0)
   call read_xyz(trim(xyz_path), natm, zint, at_r)
   call trc_basis_from_json(trim(bas_path), natm, zint, at_r, bas, err, force_cart=.true.)
   call stop_on_error()
   call bas%to_device()
   call la%init(bas%nao)
   nocc = sum(zint)/2
   sopts%df = trim(aux_path) /= "none"
   sopts%conv_energy = 1.0e-10_dp
   sopts%conv_density = 1.0e-8_dp
   sopts%max_iteration = 200
   call tm%start()
   if (sopts%df) then
      call trc_basis_from_json(trim(aux_path), natm, zint, at_r, aux, err, force_cart=.true.)
      call stop_on_error()
      call aux%to_device()
      call pl%build(bas, 1.0e-12_dp)
      call pl%to_device()
      call dfjk%setup(bas, aux, pl, la, err, nocc_hint=nocc)
      call stop_on_error()
      call trc_scf_run(bas, nocc, nocc, sopts, scf, la=la, scf_dfjk=dfjk)
   else
      call trc_scf_run(bas, nocc, nocc, sopts, scf, la=la)
   end if
   call tm%stop()
   call global_logger%info("bench_imagfreq: "//trim(xyz_path)//", "//trim(bas_path)//", "//to_string(bas%nao)// &
                           " functions, "//to_string(nocc)//" occupied, E(SCF) "//to_string(scf%energy, "f18.10")// &
                           " Eh in "//to_string(tm%get_elapsed_time(), "f9.3")//" s")

   opts%host_max_pairs = host_max
   allocate (t(0:repeats))
   do k = 0, repeats
      opts%verbose = k == repeats
      if (sopts%df) then
         call trc_imagfreq_solve(bas, la, scf, nocc, sopts, opts, res, dfjk)
      else
         call trc_imagfreq_solve(bas, la, scf, nocc, sopts, opts, res)
      end if
      err = res%err
      call stop_on_error()
      t(k) = res%seconds
   end do
   c6 = 0.0_dp
   do f = 1, ubound(res%freq, 1)
      iso = (res%dd(1, 1, f) + res%dd(2, 2, f) + res%dd(3, 3, f))/3.0_dp
      c6 = c6 + 3.0_dp/PI*res%weight(f)*iso**2
   end do
   call global_logger%info("response wall time (s): warm-up "//to_string(t(0), "f9.4")//", best "// &
                           to_string(minval(t(1:)), "f9.4")//", mean "//to_string(sum(t(1:))/repeats, "f9.4")// &
                           " of "//to_string(repeats))
   call global_logger%info("static alpha xx yy zz (bohr^3): "//to_string(res%dd(1, 1, 0), "f16.8")// &
                           to_string(res%dd(2, 2, 0), "f16.8")//to_string(res%dd(3, 3, 0), "f16.8"))
   call global_logger%info("static quadrupole trace (bohr^5): "// &
                           to_string(sum([(res%qq(k, k, 0), k=1, 6)]), "f18.8")//"   C6 (Eh bohr^6): "// &
                           to_string(c6, "f18.8")//"   residual "//to_string(res%residual, "es9.2"))
   if (sopts%df) then
      call dfjk%release()
      call pl%release()
      call aux%release()
   end if
   call la%release()
   call bas%release()

contains

   subroutine stop_on_error()
      !! A benchmark has nothing to report after a failure.
      if (.not. err%has_error()) return
      call global_logger%error("bench_imagfreq: "//err%get_message())
      error stop 1
   end subroutine stop_on_error

end program bench_imagfreq
