program bench_esp_damping
   !!
   !! Where the electrostatic damping fit's time goes (trc_esp_damping.F90), on
   !! a real molecule in a real basis:
   !!
   !!   bench_esp_damping <xyz> <basis.json> [charge] [repeats] [multipoles]
   !!
   !! Converges RHF once, then runs grid, potential and both fits `repeats`
   !! times (default 5) after one warm-up call, which on a GPU also pays for
   !! loading the kernels and is reported apart, with the density and the basis
   !! left on the device. The step table is the module's own, summed over the
   !! repeats. Two tables follow, each entry the best of `repeats`:
   !!
   !!  * the potential alone, by grid points per launch;
   !!  * the two fits alone, by route: the host loops, and the device ones with
   !!    1 to 5 golden-section steps per launch (`probe_levels`). They decide
   !!    DEVICE_LEVELS and DEVICE_MIN_POINTS. The host route is left out above
   !!    HOST_LIMIT point-centre pairs, where one core takes minutes.
   !!
   !! THE MULTIPOLES. Without a file they are MADE UP, for timing only: bonds
   !! by covalent radii, 0.4 electrons to each bond midpoint from each of its
   !! atoms, the rest of the electrons on the atoms, no dipoles or quadrupoles.
   !! The grid and the work per sweep are those of real multipoles, but the
   !! number of sweeps, the misfit and the exponents are not. A file has a line
   !! per centre: atom i, atom j (0 for an atom), then the electrons' charge,
   !! X Y Z, XX YY ZZ XY XZ YZ in atomic units. The first line of the output
   !! says which was used.
   !!
   !! The checkable numbers are the grid's point count, the mean potential, and
   !! the misfits and mean exponents of the fits. They must be the same on every
   !! build and in every row.
   !!
   !! A timing is not a pass, so this is built and not registered as a test.
   !!
   use pic_types, only: dp
   use pic_timer, only: timer_type
   use trc_api, only: trc_basis_t, trc_bind_device
   use trc_basis_json, only: trc_basis_from_json
   use trc_constants, only: trc_covalent_radius
   use trc_error, only: error_t
   use trc_esp_damping, only: trc_damping_centres_t, trc_damping_options_t, trc_damping_t, trc_damping_parameters, trc_damping_grid, &
                              trc_damping_potential, trc_damping_exponents, DAMP_FIT_HOST, DAMP_FIT_DEVICE, &
                              DAMP_MAX_LEVELS
   use trc_scf_driver, only: trc_scf_options_t, trc_scf_result_t, trc_scf_run
   use trc_sph, only: sph_sph_to_cart
   use trc_step_table, only: step_table_t
   use trc_test_basis, only: read_xyz
   implicit none

   real(dp), parameter :: HOST_LIMIT = 3.0e6_dp

   character(len=256) :: xyzfile, bas_json, arg
   integer :: nat, charge, repeats, nelec, dev, n, i, k, levels
   integer, allocatable :: at_z(:)
   real(dp), allocatable :: r(:, :), density(:, :), grid(:, :), v(:)
   real(dp) :: warm_up, seconds, total, best
   type(trc_basis_t) :: bas
   type(trc_scf_options_t) :: opts
   type(trc_scf_result_t) :: res
   type(trc_damping_centres_t) :: centres
   type(trc_damping_options_t) :: how
   type(trc_damping_t) :: damping
   type(step_table_t) :: steps
   type(error_t) :: err
   type(timer_type) :: tm

   if (command_argument_count() < 2) then
      print '(a)', 'usage: bench_esp_damping <xyz> <basis.json> [charge] [repeats] [multipoles]'; stop 1
   end if
   call get_command_argument(1, xyzfile)
   call get_command_argument(2, bas_json)
   charge = 0
   repeats = 5
   if (command_argument_count() >= 3) then
      call get_command_argument(3, arg); read (arg, *) charge
   end if
   if (command_argument_count() >= 4) then
      call get_command_argument(4, arg); read (arg, *) repeats
   end if
   if (repeats < 1) then
      print '(a)', 'bench_esp_damping: repeats must be at least 1'; stop 1
   end if

   dev = trc_bind_device(0)
   call read_xyz(trim(xyzfile), nat, at_z, r)
   nelec = sum(at_z) - charge
   if (mod(nelec, 2) /= 0) then
      print '(a)', 'bench_esp_damping: closed shells only'; stop 1
   end if
   if (command_argument_count() >= 5) then
      call get_command_argument(5, arg)
      call read_multipoles(trim(arg))
      print '(a)', 'bench_esp_damping: multipoles from '//trim(arg)
   else
      call made_up_multipoles()
      print '(a)', 'bench_esp_damping: MADE-UP multipoles, for timing only: misfit, exponents and sweeps mean nothing'
   end if
   n = size(centres%electronic)

   call trc_basis_from_json(trim(bas_json), nat, at_z, r, bas, err)
   call stop_on_error()
   call bas%to_device()
   opts%conv_energy = 1.0e-10_dp; opts%conv_diis = 1.0e-8_dp; opts%max_iteration = 100
   call tm%start()
   call trc_scf_run(bas, nelec/2, nelec/2, opts, res)
   if (.not. res%converged) then
      print '(a)', 'bench_esp_damping: SCF did not converge'; stop 1
   end if
   print '(a,i0,a,i0,a,i0,a,i0,a,f0.10,a,f8.3,a)', 'bench_esp_damping: ', nat, ' atoms, ', n, ' centres, ', bas%nshell, &
      ' shells, ', bas%nao, ' Cartesian AOs; E(RHF) ', res%energy, ' in ', tm%get_elapsed_time(), ' s'
   allocate (density(bas%nao, bas%nao))
   if (bas%spherical) then
      !$acc enter data copyin(res%dmat) create(density)
      call sph_sph_to_cart(bas, res%dmat(:, :, 1), density)
      !$acc update self(density)
      !$acc exit data delete(res%dmat, density)
   else
      density = res%dmat(:, :, 1)
   end if

   !$acc enter data copyin(density)
   call tm%start()
   call trc_damping_parameters(bas, density, centres, damping, err)
   warm_up = tm%get_elapsed_time()
   call stop_on_error()
   total = 0.0_dp
   best = huge(1.0_dp)
   do i = 1, repeats
      call tm%start()
      call trc_damping_parameters(bas, density, centres, damping, err, steps=steps)
      seconds = tm%get_elapsed_time()
      total = total + seconds
      best = min(best, seconds)
   end do
   call stop_on_error()
   print '(/,a)', 'everything, density and basis resident on the device'
   print '(a,f12.3)', '  warm-up call, ms          ', 1.0e3_dp*warm_up
   print '(a,i0,a,2f12.3)', '  mean and best of ', repeats, ', ms ', 1.0e3_dp*total/repeats, 1.0e3_dp*best
   print '(a,i0)', '  grid points ', damping%n_points
   print '(a,2f16.10,a,2i4)', '  misfit, kcal/mol, exponential and Gaussian ', damping%exponential%rms, &
      damping%gaussian%rms, '   sweeps ', damping%exponential%sweeps, damping%gaussian%sweeps
   print '(a,2f16.10)', '  mean exponent                              ', sum(damping%exponential%alpha)/n, &
      sum(damping%gaussian%alpha)/n
   call steps%report(total, 0, 1)

   call trc_damping_grid(at_z, centres, grid, err)
   call stop_on_error()
   print '(/,a)', 'potential alone: points per launch (0: the module''s choice), ms, mean potential in Eh/e'
   do k = 0, 5
      how = trc_damping_options_t()
      if (k > 0) how%block_points = 500*4**k
      if (how%block_points > size(grid, 2)) exit
      best = huge(1.0_dp)
      do i = 1, repeats
         call tm%start()
         call trc_damping_potential(bas, density, grid, v, err, how)
         best = min(best, tm%get_elapsed_time())
      end do
      call stop_on_error()
      print '(2x,i10,f14.3,f20.12)', how%block_points, 1.0e3_dp*best, sum(v)/size(v)
   end do
   !$acc exit data delete(density)

   print '(/,a)', 'both fits alone: route, ms, misfits, mean exponents'
   do levels = 0, DAMP_MAX_LEVELS
      how = trc_damping_options_t(fit_route=DAMP_FIT_DEVICE, probe_levels=levels)
      if (levels == 0) then
         if (real(n, dp)*real(size(grid, 2), dp) > HOST_LIMIT) cycle
         how = trc_damping_options_t(fit_route=DAMP_FIT_HOST)
      end if
      best = huge(1.0_dp)
      do i = 1, repeats
         call tm%start()
         call trc_damping_exponents(centres, grid, v, damping, err, how)
         best = min(best, tm%get_elapsed_time())
      end do
      call stop_on_error()
      write (arg, '(a,i0,a)') 'device, ', levels, ' per launch'
      if (levels == 0) arg = 'host'
      print '(2x,a22,f14.3,4f16.10)', arg(1:22), 1.0e3_dp*best, damping%exponential%rms, damping%gaussian%rms, &
         sum(damping%exponential%alpha)/n, sum(damping%gaussian%alpha)/n
   end do
   call bas%release()

contains

   subroutine stop_on_error()
      if (.not. err%has_error()) return
      print '(a)', 'bench_esp_damping: '//err%get_message()
      stop 1
   end subroutine stop_on_error

   subroutine place_centres(n_centre)
      !! `points` from `atoms`; the multipoles allocated, zero
      integer, intent(in) :: n_centre
      integer :: c
      allocate (centres%points(3, n_centre))
      allocate (centres%electronic(n_centre), centres%dipole(3, n_centre), centres%quadrupole(6, n_centre), source=0.0_dp)
      do c = 1, n_centre
         centres%points(:, c) = r(:, centres%atoms(1, c))
         if (centres%atoms(2, c) > 0) centres%points(:, c) = 0.5_dp*(centres%points(:, c) + r(:, centres%atoms(2, c)))
      end do
   end subroutine place_centres

   subroutine made_up_multipoles()
      integer :: a, b, c, pass
      do pass = 1, 2
         c = nat
         do a = 2, nat
            do b = 1, a - 1
               if (norm2(r(:, a) - r(:, b)) > 1.2_dp*(trc_covalent_radius(at_z(a), err) + trc_covalent_radius(at_z(b), err))) cycle
               c = c + 1
               if (pass == 2) centres%atoms(:, c) = [a, b]
            end do
         end do
         if (pass == 1) allocate (centres%atoms(2, c), source=0)
      end do
      call stop_on_error()
      centres%atoms(1, 1:nat) = [(a, a=1, nat)]
      call place_centres(c)
      centres%electronic(1:nat) = -real(at_z, dp)*real(nelec, dp)/real(sum(at_z), dp)
      do c = nat + 1, size(centres%electronic)
         centres%electronic(c) = -0.8_dp
         centres%electronic(centres%atoms(:, c)) = centres%electronic(centres%atoms(:, c)) + 0.4_dp
      end do
   end subroutine made_up_multipoles

   subroutine read_multipoles(filename)
      character(len=*), intent(in) :: filename
      real(dp) :: row(10)
      integer :: u, ios, c, n_line, pair(2), pass
      open (newunit=u, file=filename, status='old', action='read')
      do pass = 1, 2
         n_line = 0
         do
            read (u, *, iostat=ios) pair, row
            if (ios /= 0) exit
            n_line = n_line + 1
            if (pass == 2) centres%atoms(:, n_line) = pair
         end do
         if (pass == 1) allocate (centres%atoms(2, n_line))
         rewind (u)
      end do
      call place_centres(n_line)
      do c = 1, n_line
         read (u, *) pair, row
         centres%electronic(c) = row(1)
         centres%dipole(:, c) = row(2:4)
         centres%quadrupole(:, c) = row(5:10)
      end do
      close (u)
   end subroutine read_multipoles
end program bench_esp_damping
