module check_efp_quantum_suite
   !! The fragment interaction energy with Hartree-Fock close pairs (trc_efp_quantum, trc_efp_quantum_pair).
   !!
   !! Against pyscf (test/pyscf_refs/efp_quantum_water_ammonia.ref, gen_efp_quantum of generate.py): the frozen and the relaxed
   !! interaction energy of three pairs of test/efp/water_ammonia.xyz, in the potentials' own basis; and the damped
   !! dispersion of all six fragments against a sum over the files' tensors in Python. The rest is held to what it must
   !! be: with no close pair the multipole terms are EFP2's, and the close pairs' share is taken off them once.
   use, intrinsic :: iso_fortran_env, only: error_unit
   use pic_strings, only: to_string
   use pic_types, only: dp
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use pyscf_ref_io, only: ref_require, ref_read_vector, ref_read_real, ref_close
   use trc_efp_energy, only: trc_efp_energy_t, trc_efp_energy_options_t, trc_efp_energy_compute
   use trc_efp_potential, only: trc_efp_potential_t
   use trc_efp_quantum, only: trc_efp_quantum_energy_t, trc_efp_quantum_options_t, trc_efp_quantum_compute
   use trc_efp_quantum_pair, only: efp_quantum_pair_energies, efp_quantum_pair_options_t
   use trc_efp_read, only: trc_efp_read_file
   use trc_efp_system, only: trc_efp_system_t, trc_efp_system_build, efp_system_assign
   use trc_error, only: error_t
   use trc_test_basis, only: read_xyz
   implicit none
   private
   public :: collect_efp_quantum

   character(len=*), parameter :: REF = "efp_quantum_water_ammonia.ref"
   integer, parameter :: PAIRS(2, 3) = reshape([1, 2, 1, 3, 3, 5], [2, 3])
      !! Those of the reference: a hydrogen bond to ammonia and two waters near water

contains

   subroutine collect_efp_quantum(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("frozen and relaxed Hartree-Fock pairs vs pyscf", test_pairs), &
                  new_unittest("density-fitted pairs", test_fitted), &
                  new_unittest("damped dispersion vs a sum over the files' tensors", test_dispersion), &
                  new_unittest("the correlation's change of the electrostatics, against pyscf", test_correlation), &
                  new_unittest("without close pairs the multipoles are EFP2's", test_far), &
                  new_unittest("the terms of a cluster add up", test_cluster), &
                  new_unittest("refusals", test_refusals) &
                  ]
   end subroutine collect_efp_quantum

   subroutine load(error, potentials, type_of, r)
      type(error_type), allocatable, intent(out) :: error
      type(trc_efp_potential_t), allocatable, intent(out) :: potentials(:)
      integer, allocatable, intent(out) :: type_of(:)
      real(dp), allocatable, intent(out) :: r(:, :)
      type(error_t) :: err
      integer, allocatable :: z(:)
      integer :: natm
      allocate (potentials(2))
      call trc_efp_read_file("efp/water.efp", potentials(1), err)
      call trc_efp_read_file("efp/ammonia.efp", potentials(2), err)
      call read_xyz("efp/water_ammonia.xyz", natm, z, r)
      if (.not. err%has_error()) call efp_system_assign(potentials, z, r, type_of, err)
      call check(error,.not. err%has_error(), "the potentials do not load: "//err%get_message())
   end subroutine load

   subroutine pair_energies(error, options, frozen, relaxed, correlation)
      type(error_type), allocatable, intent(out) :: error
      type(efp_quantum_pair_options_t), intent(in) :: options
      real(dp), intent(out) :: frozen(:), relaxed(:)
      real(dp), intent(out), optional :: correlation(:)
      type(trc_efp_potential_t), allocatable :: potentials(:)
      type(trc_efp_system_t) :: system
      type(error_t) :: err
      integer, allocatable :: type_of(:)
      real(dp), allocatable :: r(:, :)
      call load(error, potentials, type_of, r)
      if (allocated(error)) return
      call trc_efp_system_build(potentials, type_of, r, system, err)
      if (.not. err%has_error()) call efp_quantum_pair_energies(potentials, system, PAIRS, options, frozen, relaxed, err, correlation)
      call check(error,.not. err%has_error(), err%get_message())
      call system%release()
   end subroutine pair_energies

   subroutine reference(frozen, relaxed, dispersion, a)
      real(dp), intent(out) :: frozen(3), relaxed(3), dispersion(2), a(2)
      real(dp) :: correlation(3)
      integer :: u
      call ref_require(REF, u)
      call ref_read_vector(u, "FROZEN", 3, frozen)
      call ref_read_vector(u, "RELAXED", 3, relaxed)
      call ref_read_vector(u, "CORRELATION", 3, correlation)
      call ref_read_real(u, "A1", a(1))
      call ref_read_real(u, "A2", a(2))
      call ref_read_real(u, "DISPERSION_E6", dispersion(1))
      call ref_read_real(u, "DISPERSION_E8", dispersion(2))
      call ref_close(u)
   end subroutine reference

   subroutine test_pairs(error)
      type(error_type), allocatable, intent(out) :: error
      real(dp) :: frozen(3), relaxed(3), want_frozen(3), want_relaxed(3), dispersion(2), a(2)
      call reference(want_frozen, want_relaxed, dispersion, a)
      call pair_energies(error, efp_quantum_pair_options_t(conv_energy=1.0e-9_dp, conv_diis=1.0e-6_dp), frozen, relaxed)
      if (allocated(error)) return
      ! The files' eight decimals and those of the geometry are what is left.
      call check(error, maxval(abs(frozen - want_frozen)) < 2.0e-7_dp, "frozen "// &
                 to_string(maxval(abs(frozen - want_frozen)), "es10.2"))
      if (allocated(error)) return
      call check(error, maxval(abs(relaxed - want_relaxed)) < 2.0e-7_dp, "relaxed "// &
                 to_string(maxval(abs(relaxed - want_relaxed)), "es10.2"))
      if (allocated(error)) return
      call pair_energies(error, efp_quantum_pair_options_t(), frozen, relaxed)
      if (allocated(error)) return
      ! 0.01 kcal/mol, what the default thresholds are for
      call check(error, maxval(abs(relaxed - want_relaxed)) < 1.6e-5_dp, "relaxed, default thresholds "// &
                 to_string(maxval(abs(relaxed - want_relaxed)), "es10.2"))
   end subroutine test_pairs

   subroutine test_fitted(error)
      type(error_type), allocatable, intent(out) :: error
      type(efp_quantum_pair_options_t) :: options
      real(dp) :: frozen(3), relaxed(3), want_frozen(3), want_relaxed(3), dispersion(2), a(2)
      call reference(want_frozen, want_relaxed, dispersion, a)
      options%fitting_basis = "basis_sets/def2-universal-jkfit.json"
      call pair_energies(error, options, frozen, relaxed)
      if (allocated(error)) return
      call check(error, maxval(abs(frozen - want_frozen)) < 5.0e-5_dp .and. maxval(abs(relaxed - want_relaxed)) < 5.0e-5_dp, &
                 "fitted "//to_string(maxval(abs(frozen - want_frozen)), "es10.2")// &
                 to_string(maxval(abs(relaxed - want_relaxed)), "es10.2"))
      if (allocated(error)) return
      call check(error, maxval(abs(frozen - want_frozen)) > 1.0e-8_dp, "the fitting basis was not used")
   end subroutine test_fitted

   subroutine test_correlation(error)
      type(error_type), allocatable, intent(out) :: error
      type(efp_quantum_pair_options_t) :: options
      real(dp) :: frozen(3), relaxed(3), change(3), want(3)
      integer :: u, turn
      call ref_require(REF, u)
      call ref_read_vector(u, "FROZEN", 3, frozen)
      call ref_read_vector(u, "RELAXED", 3, relaxed)
      call ref_read_vector(u, "CORRELATION", 3, want)
      call ref_close(u)
      options%grid_level = 3
      do turn = 1, 2
         call pair_energies(error, options, frozen, relaxed, change)
         if (allocated(error)) return
         ! The two programs' grids, and then the fitting error too
         call check(error, maxval(abs(change - want)) < merge(3.0e-7_dp, 3.0e-6_dp, turn == 1), "correlation "// &
                    to_string(maxval(abs(change - want)), "es10.2"))
         if (allocated(error)) return
         options%fitting_basis = "basis_sets/def2-universal-jkfit.json"
      end do
      options%functional = ""
      call pair_energies(error, options, frozen, relaxed, change)
      if (allocated(error)) return
      call check(error, maxval(abs(change)) < 1.0e-6_dp, "Hartree-Fock densities have no change")
   end subroutine test_correlation

   subroutine whole(error, options, energy, efp2)
      !! Both energies of the six fragments, with the same induction
      type(error_type), allocatable, intent(out) :: error
      type(trc_efp_quantum_options_t), intent(in) :: options
      type(trc_efp_quantum_energy_t), intent(out) :: energy
      type(trc_efp_energy_t), intent(out) :: efp2
      type(trc_efp_potential_t), allocatable :: potentials(:)
      type(trc_efp_energy_options_t) :: plain
      type(error_t) :: err
      integer, allocatable :: type_of(:)
      real(dp), allocatable :: r(:, :)
      call load(error, potentials, type_of, r)
      if (allocated(error)) return
      plain%induction = options%induction
      plain%timings = .false.
      call trc_efp_quantum_compute(potentials, type_of, r, energy, err, options)
      if (.not. err%has_error()) call trc_efp_energy_compute(potentials, type_of, r, efp2, err, plain)
      call check(error,.not. err%has_error(), err%get_message())
   end subroutine whole

   subroutine test_dispersion(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_efp_quantum_options_t) :: options
      type(trc_efp_quantum_energy_t) :: energy
      type(trc_efp_energy_t) :: efp2
      real(dp) :: frozen(3), relaxed(3), want(2), a(2)
      call reference(frozen, relaxed, want, a)
      options%close_ratio = 0.0_dp
      options%timings = .false.
      options%parameters%a1 = a(1)
      options%parameters%a2 = a(2)
      call whole(error, options, energy, efp2)
      if (allocated(error)) return
      call check(error, abs(energy%dispersion_e6 - want(1)) < 1.0e-9_dp .and. abs(energy%dispersion_e8 - want(2)) < 1.0e-9_dp, &
                 "E6 and E8 "//to_string(energy%dispersion_e6 - want(1), "es10.2")// &
                 to_string(energy%dispersion_e8 - want(2), "es10.2"))
   end subroutine test_dispersion

   subroutine test_far(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_efp_quantum_options_t) :: options
      type(trc_efp_quantum_energy_t) :: energy
      type(trc_efp_energy_t) :: efp2
      options%close_ratio = 0.0_dp
      options%timings = .false.
      call whole(error, options, energy, efp2)
      if (allocated(error)) return
      call check(error, energy%close_pairs == 0 .and. abs(energy%first_order) + abs(energy%relaxation) == 0.0_dp, &
                 "there are close pairs")
      if (allocated(error)) return
      call check(error, abs(energy%far_electrostatics - efp2%electrostatics) < 1.0e-14_dp .and. &
                 abs(energy%many_body - efp2%polarization) < 1.0e-14_dp .and. abs(efp2%polarization) > 1.0e-4_dp, &
                 "the multipoles differ")
   end subroutine test_far

   subroutine test_cluster(error)
      !! Fragment 6 is ten Angstrom and more from the others: beyond any close pair, and its electrostatics are small
      type(error_type), allocatable, intent(out) :: error
      type(trc_efp_quantum_options_t) :: options
      type(trc_efp_quantum_energy_t) :: energy
      type(trc_efp_energy_t) :: efp2
      real(dp) :: frozen(3), relaxed(3), want(2), a(2)
      call reference(frozen, relaxed, want, a)
      options%timings = .false.
      call whole(error, options, energy, efp2)
      if (allocated(error)) return
      call check(error, energy%close_pairs, 9, "close pairs of the five fragments that are together, two of which are 2.06 radii apart")
      if (allocated(error)) return
      call check(error, abs(energy%total - (energy%first_order + energy%relaxation + energy%far_electrostatics + &
                                            energy%many_body + energy%dispersion_e6 + energy%dispersion_e8 + &
                                            energy%correlation)) < 1.0e-14_dp .and. abs(energy%correlation) > 1.0e-6_dp, &
                 "the total")
      if (allocated(error)) return
      ! What is left of the multipoles once the nine pairs are taken off is that of the far water and of one pair more.
      call check(error, abs(energy%far_electrostatics) < 5.0e-4_dp .and. abs(energy%far_electrostatics) > 1.0e-8_dp .and. &
                 abs(efp2%electrostatics) > 1.0e-3_dp, "far electrostatics "//to_string(energy%far_electrostatics, "es12.4"))
      if (allocated(error)) return
      call check(error, abs(energy%many_body) < 0.5_dp*abs(efp2%polarization) .and. abs(energy%many_body) > 1.0e-7_dp, &
                 "many-body induction "//to_string(energy%many_body, "es12.4"))
   end subroutine test_cluster

   subroutine test_refusals(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_efp_potential_t), allocatable :: potentials(:)
      type(trc_efp_quantum_energy_t) :: energy
      type(error_t) :: err
      integer, allocatable :: type_of(:)
      real(dp), allocatable :: r(:, :)
      call load(error, potentials, type_of, r)
      if (allocated(error)) return
      potentials(2)%has_transfer = .false.
      call trc_efp_quantum_compute(potentials, type_of, r, energy, err)
      call check(error, index(err%get_message(), "no canonical orbitals") > 0, "no orbitals: "//err%get_message())
      if (allocated(error)) return
      call err%clear()
      potentials(2)%has_transfer = .true.
      potentials(2)%has_quadquad = .false.
      call trc_efp_quantum_compute(potentials, type_of, r, energy, err)
      call check(error, index(err%get_message(), "lacks its static or dynamic") > 0, "no quadrupoles: "//err%get_message())
   end subroutine test_refusals

end module check_efp_quantum_suite

program check_efp_quantum
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite
   use trc_api, only: trc_bind_device
   use check_efp_quantum_suite, only: collect_efp_quantum
   implicit none
   integer :: stat, dev

   dev = trc_bind_device(0)
   stat = 0
   call run_testsuite(collect_efp_quantum, error_unit, stat, parallel=.false.)
   if (stat > 0) then
      write (error_unit, "(i0, a)") stat, " test(s) failed"
      error stop 1
   end if
end program check_efp_quantum
