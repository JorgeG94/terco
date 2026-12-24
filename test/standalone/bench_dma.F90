program bench_dma
   !!
   !! Where the distributed multipole analysis's time goes (trc_dma.F90), on a
   !! real molecule in a real basis:
   !!
   !!   bench_dma <xyz> <basis.json> [charge] [repeats]
   !!
   !! Converges RHF once, then runs the analysis `repeats` times (default 20)
   !! after one warm-up call, which on a GPU also pays for loading the kernel
   !! and is reported apart. Twice over: with the density on the host, so that
   !! every call moves it, and with the density and the basis left on the
   !! device, which is what a driver that keeps them there would pay. The step
   !! table is the module's own (setup, to device, kernel, from device,
   !! reduction), summed over the repeats.
   !!
   !! The checkable numbers are the electrons found, the dipole of electrons
   !! and nuclei recomposed at the origin (the SCF's own dipole), and the sum
   !! of the squares of every multipole, which no wrong site can leave alone.
   !! All three must be the same on every build and in both halves.
   !!
   !! A timing is not a pass, so this is built and not registered as a test.
   !!
   use pic_types, only: dp
   use pic_timer, only: timer_type
   use trc_api, only: trc_basis_t, trc_bind_device
   use trc_basis_json, only: trc_basis_from_json
   use trc_dma, only: trc_dma_sites_t, trc_dma_t, trc_dma_sites, trc_dma_multipoles
   use trc_error, only: error_t
   use trc_scf_driver, only: trc_scf_options_t, trc_scf_result_t, trc_scf_run
   use trc_sph, only: sph_sph_to_cart
   use trc_step_table, only: step_table_t
   use trc_test_basis, only: read_xyz
   implicit none

   character(len=256) :: xyzfile, bas_json, arg
   integer :: nat, charge, repeats, nelec, dev
   integer, allocatable :: at_z(:)
   real(dp), allocatable :: r(:, :), density(:, :)
   type(trc_basis_t) :: bas, host_bas
   type(trc_scf_options_t) :: opts
   type(trc_scf_result_t) :: res
   type(trc_dma_sites_t) :: sites
   type(error_t) :: err
   type(timer_type) :: tm

   if (command_argument_count() < 2) then
      print '(a)', 'usage: bench_dma <xyz> <basis.json> [charge] [repeats]'; stop 1
   end if
   call get_command_argument(1, xyzfile)
   call get_command_argument(2, bas_json)
   charge = 0
   repeats = 20
   if (command_argument_count() >= 3) then
      call get_command_argument(3, arg); read (arg, *) charge
   end if
   if (command_argument_count() >= 4) then
      call get_command_argument(4, arg); read (arg, *) repeats
   end if
   if (repeats < 1) then
      print '(a)', 'bench_dma: repeats must be at least 1'; stop 1
   end if

   dev = trc_bind_device(0)
   call read_xyz(trim(xyzfile), nat, at_z, r)
   nelec = sum(at_z) - charge
   if (mod(nelec, 2) /= 0) then
      print '(a)', 'bench_dma: closed shells only'; stop 1
   end if
   call trc_basis_from_json(trim(bas_json), nat, at_z, r, bas, err)
   if (err%has_error()) then
      print '(a)', 'bench_dma: '//err%get_message(); stop 1
   end if
   call bas%to_device()

   opts%conv_energy = 1.0e-10_dp; opts%conv_diis = 1.0e-8_dp; opts%max_iteration = 100
   call tm%start()
   call trc_scf_run(bas, nelec/2, nelec/2, opts, res)
   if (.not. res%converged) then
      print '(a)', 'bench_dma: SCF did not converge'; stop 1
   end if
   print '(a,i0,a,i0,a,i0,a,f0.10,a,f8.3,a)', 'bench_dma: ', nat, ' atoms, ', bas%nshell, ' shells, ', bas%nao, &
      ' Cartesian AOs; E(RHF) ', res%energy, ' in ', tm%get_elapsed_time(), ' s'

   allocate (density(bas%nao, bas%nao))
   if (bas%spherical) then
      call sph_sph_to_cart(bas, res%dmat(:, :, 1), density)
   else
      density = res%dmat(:, :, 1)
   end if
   call trc_dma_sites(bas, sites, err)
   if (err%has_error()) then
      print '(a)', 'bench_dma: '//err%get_message(); stop 1
   end if

   ! A second copy of the basis that never goes to the device: release() frees the host arrays too.
   call trc_basis_from_json(trim(bas_json), nat, at_z, r, host_bas, err)
   call measure(host_bas, 'density and basis moved by every call')
   !$acc enter data copyin(density)
   call measure(bas, 'density and basis resident on the device')
   !$acc exit data delete(density)
   call bas%release()

contains

   subroutine measure(b, what)
      type(trc_basis_t), intent(in) :: b
      character(len=*), intent(in) :: what
      type(trc_dma_t) :: m
      type(step_table_t) :: steps
      real(dp) :: warm_up, seconds, total, best, dipole(3)
      integer :: i, c

      call tm%start()
      call trc_dma_multipoles(b, density, sites, m, err)
      warm_up = tm%get_elapsed_time()
      total = 0.0_dp
      best = huge(1.0_dp)
      do i = 1, repeats
         call tm%start()
         call trc_dma_multipoles(b, density, sites, m, err, steps=steps)
         seconds = tm%get_elapsed_time()
         total = total + seconds
         best = min(best, seconds)
      end do
      if (err%has_error()) then
         print '(a)', 'bench_dma: '//err%get_message(); stop 1
      end if

      do c = 1, 3
         dipole(c) = sum(m%dipole(c, :)) + sum((m%electronic + m%nuclear)*sites%points(c, :))
      end do
      print '(/,a)', what
      print '(a,f12.3)', '  warm-up call, ms          ', 1.0e3_dp*warm_up
      print '(a,i0,a,2f12.3)', '  mean and best of ', repeats, ', ms ', 1.0e3_dp*total/repeats, 1.0e3_dp*best
      print '(a,i0,a,f18.10)', '  points ', size(m%electronic), ', electrons ', -sum(m%electronic)
      print '(a,3f18.10)', '  dipole, a.u.   ', dipole
      print '(a,f18.8)', '  sum of squares ', sum(m%electronic**2) + sum(m%dipole**2) + sum(m%quadrupole**2) + &
         sum(m%octupole**2)
      call steps%report(total, 0, 1)
   end subroutine measure
end program bench_dma
