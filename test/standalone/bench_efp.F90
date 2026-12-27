program bench_efp
   !! Wall time of the EFP2 interaction energy (trc_efp_energy_compute) of a cube of fragments, of its gradient
   !! (trc_efp_gradient_compute), and of a step of a trajectory (trc_efp_session: both, the fragments kept on the device),
   !! stage by stage.
   !!
   !! Usage: bench_efp repeats n spacing potential.efp [potential.efp ...]
   !!
   !! n**3 fragments sit on a cubic lattice, `spacing` Angstrom apart, each turned differently but the same in every run;
   !! the potentials take turns. Each is computed `repeats` times after one round that is not counted, and the best
   !! and mean time are printed. The step table of every round comes from the library. The terms of the last round are
   !! numbers to compare between builds. Water at 3.1 Angstrom has the density of the liquid.
   use pic_types, only: dp
   use pic_logger, only: global_logger
   use pic_timer, only: timer_type
   use trc_api, only: trc_bind_device
   use trc_efp_energy, only: trc_efp_energy_t, trc_efp_energy_compute
   use trc_efp_gradient, only: trc_efp_gradient_t, trc_efp_gradient_compute, N_EFP_GRAD
   use trc_efp_potential, only: trc_efp_potential_t
   use trc_efp_read, only: trc_efp_read_file
   use trc_efp_session, only: trc_efp_session_t
   use trc_error, only: error_t
   implicit none

   real(dp), parameter :: BOHR = 0.529177210903_dp
   integer, parameter :: FIRST_FILE = 4
   type(trc_efp_potential_t), allocatable :: potentials(:)
   type(trc_efp_energy_t) :: energy
   type(trc_efp_gradient_t) :: gradient
   type(trc_efp_session_t) :: session
   type(error_t) :: error
   type(timer_type) :: clock
   character(len=1024) :: arg
   character(len=160) :: line
   integer, allocatable :: type_of(:)
   real(dp), allocatable :: r(:, :)
   real(dp) :: spacing, best, total, wall
   integer :: repeats, n, f, k, at, dev

   if (command_argument_count() < FIRST_FILE) error stop "usage: bench_efp repeats n spacing potential.efp [...]"
   call get_command_argument(1, arg)
   read (arg, *) repeats
   repeats = max(1, repeats)
   call get_command_argument(2, arg)
   read (arg, *) n
   call get_command_argument(3, arg)
   read (arg, *) spacing
   spacing = spacing/BOHR
   allocate (potentials(command_argument_count() - FIRST_FILE + 1))
   do k = 1, size(potentials)
      call get_command_argument(FIRST_FILE - 1 + k, arg)
      call trc_efp_read_file(trim(arg), potentials(k), error)
      if (error%has_error()) call stop_with(error%get_message())
   end do
   dev = trc_bind_device(0)

   allocate (type_of(n**3))
   type_of = [(mod(f - 1, size(potentials)) + 1, f=1, n**3)]
   allocate (r(3, sum(potentials(type_of)%n_atoms)))
   at = 0
   do f = 1, n**3
      associate (p => potentials(type_of(f)))
         call place(p%points(:, :p%n_atoms), f, r(:, at + 1:at + p%n_atoms))
         at = at + p%n_atoms
      end associate
   end do

   best = huge(1.0_dp)
   total = 0.0_dp
   do k = 0, repeats
      call clock%start()
      call trc_efp_energy_compute(potentials, type_of, r, energy, error)
      call clock%stop()
      if (error%has_error()) call stop_with(error%get_message())
      wall = clock%get_elapsed_time()
      if (k == 0) cycle
      best = min(best, wall)
      total = total + wall
   end do
   write (line, "(a,i0,a,f10.4,a,f10.4,a)") "bench_efp: ", n**3, " fragments, best ", best, " s, mean ", &
      total/repeats, " s"
   call global_logger%info(trim(line))
   write (line, "(a,5f20.12)") "bench_efp: terms ", energy%electrostatics, energy%polarization, energy%exchange_repulsion, &
      energy%dispersion, energy%charge_transfer
   call global_logger%info(trim(line))

   best = huge(1.0_dp)
   total = 0.0_dp
   do k = 0, repeats
      call clock%start()
      call trc_efp_gradient_compute(potentials, type_of, r, gradient, error)
      call clock%stop()
      if (error%has_error()) call stop_with(error%get_message())
      wall = clock%get_elapsed_time()
      if (k == 0) cycle
      best = min(best, wall)
      total = total + wall
   end do
   write (line, "(a,i0,a,f10.4,a,f10.4,a)") "bench_efp: ", n**3, " fragments, gradient best ", best, " s, mean ", &
      total/repeats, " s"
   call global_logger%info(trim(line))
   write (line, "(a,5f20.12)") "bench_efp: rms shift ", [(norm2(gradient%shift(:, k, :))/sqrt(real(3*n**3, dp)), &
                                                          k=1, N_EFP_GRAD)]
   call global_logger%info(trim(line))
   write (line, "(a,5f20.12)") "bench_efp: rms turn  ", [(norm2(gradient%turn(:, k, :))/sqrt(real(3*n**3, dp)), &
                                                          k=1, N_EFP_GRAD)]
   call global_logger%info(trim(line))

   do k = 1, size(potentials)
      call get_command_argument(FIRST_FILE - 1 + k, arg)
      call session%add_potential(trim(arg), error)
   end do
   call session%set_fragments(type_of, error)
   best = huge(1.0_dp)
   total = 0.0_dp
   do k = 0, repeats
      call clock%start()
      call session%run(r, .true., error)
      call clock%stop()
      if (error%has_error()) call stop_with(error%get_message())
      wall = clock%get_elapsed_time()
      if (k == 0) cycle
      best = min(best, wall)
      total = total + wall
   end do
   write (line, "(a,i0,a,f10.4,a,f10.4,a)") "bench_efp: ", n**3, " fragments, trajectory step best ", best, " s, mean ", &
      total/repeats, " s"
   call global_logger%info(trim(line))
   write (line, "(a,2es10.2)") "bench_efp: energy and gradient from those above ", session%energy%total - energy%total, &
      maxval(abs(session%gradient%shift - gradient%shift))
   call global_logger%info(trim(line))
   call session%release()

contains

   subroutine place(own, f, placed)
      !! Fragment `f` on its lattice point, turned about x and then z by angles that depend on `f`
      real(dp), intent(in) :: own(:, :)
      integer, intent(in) :: f
      real(dp), intent(out) :: placed(:, :)
      real(dp) :: a(3, 3), b(3, 3), centre(3), x, z
      integer :: i
      x = 2.399963_dp*real(f, dp)
      z = 1.234567_dp*real(f, dp)
      a = reshape([cos(z), sin(z), 0.0_dp, -sin(z), cos(z), 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp], [3, 3])
      b = reshape([1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, cos(x), sin(x), 0.0_dp, -sin(x), cos(x)], [3, 3])
      centre = spacing*real([mod(f - 1, n), mod((f - 1)/n, n), (f - 1)/n**2], dp)
      do i = 1, size(own, 2)
         placed(:, i) = matmul(a, matmul(b, own(:, i) - own(:, 1))) + centre
      end do
   end subroutine place

   subroutine stop_with(message)
      character(len=*), intent(in) :: message
      call global_logger%error("bench_efp: "//message)
      error stop 1
   end subroutine stop_with

end program bench_efp
