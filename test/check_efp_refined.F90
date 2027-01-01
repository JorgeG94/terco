module check_efp_refined_suite
   !! The refined energy of effective fragments (`trc_efp_energy_options_t%refined`).
   !!
   !! Against pyscf (pyscf_refs/efp_exchange_water_ammonia.ref, gen_efp_exchange of generate.py): the two parts of its exchange
   !! repulsion for three pairs of test/efp/water_ammonia.xyz, from Hartree-Fock orbitals, where the two codes solve the
   !! same equations, and from PBE0's, where their grids differ. The dispersion and the induction are those of
   !! check_efp_quantum.F90, the electrostatics those of check_efp_density.F90; here only that the energy is made of them, and
   !! that a cluster is the sum of its pairs but for the induction. The energy of a dimer against CCSD(T) is in
   !! check_cli_efp.F90.
   use pic_strings, only: to_string
   use pic_types, only: dp
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use pyscf_ref_io, only: ref_require, ref_read_vector, ref_close
   use trc_efp_density, only: efp_charges_t
   use trc_efp_energy, only: trc_efp_energy_t, trc_efp_energy_options_t, trc_efp_energy_compute
   use trc_efp_potential, only: trc_efp_potential_t
   use trc_efp_quantum_pair, only: efp_quantum_pair_correlate, efp_quantum_pair_options_t
   use trc_efp_read, only: trc_efp_read_file
   use trc_efp_system, only: efp_system_assign
   use trc_error, only: error_t
   use trc_test_basis, only: read_xyz
   implicit none
   private
   public :: collect_efp_refined

   integer, parameter :: N_PAIR = 3
   integer, parameter :: PAIRS(2, N_PAIR) = reshape([1, 2, 1, 3, 3, 5], [2, N_PAIR])
      !! Of the reference
   integer, parameter :: FIRST_PAIR = merge(1, 2, TRC_LMAX >= 3), N_KIND = 3 - FIRST_PAIR
      !! Ammonia's basis has an f shell: without f functions only the waters

contains

   subroutine collect_efp_refined(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("exchange repulsion of Hartree-Fock orbitals vs pyscf", test_hartree_fock), &
                  new_unittest("exchange repulsion of PBE0 orbitals vs pyscf", test_pbe0), &
                  new_unittest("the terms of a cluster and of its pairs", test_cluster), &
                  new_unittest("refusals", test_refusals) &
                  ]
   end subroutine collect_efp_refined

   subroutine load(error, functional, potentials, charges, type_of, r)
      type(error_type), allocatable, intent(out) :: error
      character(len=*), intent(in) :: functional
      type(trc_efp_potential_t), allocatable, intent(out) :: potentials(:)
      type(efp_charges_t), intent(out) :: charges
      integer, allocatable, intent(out) :: type_of(:)
      real(dp), allocatable, intent(out) :: r(:, :)
      type(efp_quantum_pair_options_t) :: options
      type(trc_efp_potential_t), allocatable :: corrected(:)
      type(error_t) :: err
      integer, allocatable :: z(:)
      integer :: natm
      allocate (potentials(2))
      call trc_efp_read_file("efp/water.efp", potentials(1), err)
      call trc_efp_read_file("efp/ammonia.efp", potentials(2), err)
      call read_xyz("efp/water_ammonia.xyz", natm, z, r)
      if (.not. err%has_error()) call efp_system_assign(potentials, z, r, type_of, err)
      if (.not. err%has_error()) then
         options%functional = functional
         options%fitting_basis = "basis_sets/def2-universal-jkfit.json"
         options%exchange = .true.
         call efp_quantum_pair_correlate(potentials(:N_KIND), options, corrected, err, charges)
      end if
      call check(error,.not. err%has_error(), err%get_message())
   end subroutine load

   function atoms_of(potentials, type_of, r, which) result(x)
      !! The positions of the fragments `which`
      type(trc_efp_potential_t), intent(in) :: potentials(:)
      integer, intent(in) :: type_of(:), which(:)
      real(dp), intent(in) :: r(:, :)
      real(dp), allocatable :: x(:, :)
      integer :: k, i, first
      integer, allocatable :: rows(:)
      allocate (rows(0))
      do k = 1, size(which)
         first = sum(potentials(type_of(:which(k) - 1))%n_atoms)
         rows = [rows, [(first + i, i=1, potentials(type_of(which(k)))%n_atoms)]]
      end do
      x = r(:, rows)
   end function atoms_of

   subroutine against_pyscf(error, functional, tag, tolerance)
      type(error_type), allocatable, intent(out) :: error
      character(len=*), intent(in) :: functional, tag
      real(dp), intent(in) :: tolerance
         !! Hartree
      type(trc_efp_potential_t), allocatable :: potentials(:)
      type(efp_charges_t) :: charges
      type(trc_efp_energy_options_t) :: options
      type(trc_efp_energy_t) :: energy
      type(error_t) :: err
      integer, allocatable :: type_of(:)
      real(dp), allocatable :: r(:, :)
      real(dp) :: want(N_PAIR, 2), skipped(N_PAIR), got(2)
      integer :: k, part, u

      call ref_require("efp_exchange_water_ammonia.ref", u)
      if (tag == "HF") then
         call ref_read_vector(u, "LINEAR_PBE0", N_PAIR, skipped)
         call ref_read_vector(u, "LOGARITHMIC_PBE0", N_PAIR, skipped)
      end if
      call ref_read_vector(u, "LINEAR_"//tag, N_PAIR, want(:, 1))
      call ref_read_vector(u, "LOGARITHMIC_"//tag, N_PAIR, want(:, 2))
      call ref_close(u)
      call load(error, functional, potentials, charges, type_of, r)
      options%refined = .true.
      options%timings = .false.
      do k = FIRST_PAIR, N_PAIR
         if (allocated(error)) return
         do part = 1, 2
            ! The energy has linear - logarithmic: one at a time
            options%refinement%exchange_linear = merge(1.0_dp, 0.0_dp, part == 1)
            options%refinement%exchange_logarithmic = merge(-1.0_dp, 0.0_dp, part == 2)
            call trc_efp_energy_compute(potentials(:N_KIND), type_of(PAIRS(:, k)), &
                                        atoms_of(potentials, type_of, r, PAIRS(:, k)), energy, err, options, charges)
            got(part) = energy%exchange_repulsion
         end do
         call check(error, .not. err%has_error() .and. maxval(abs(got - want(k, :))) < tolerance, "pair "//to_string(k)// &
                    ": "//to_string(got(1), "es22.14")//to_string(got(2), "es22.14")//", pyscf "// &
                    to_string(want(k, 1), "es22.14")//to_string(want(k, 2), "es22.14")//" "//err%get_message())
      end do
   end subroutine against_pyscf

   subroutine test_hartree_fock(error)
      type(error_type), allocatable, intent(out) :: error
      ! The SCF starts from the file's orbitals, which have eight decimals, and stops at the usual commutator at once.
      call against_pyscf(error, "", "HF", 1.0e-8_dp)
   end subroutine test_hartree_fock

   subroutine test_pbe0(error)
      type(error_type), allocatable, intent(out) :: error
      call against_pyscf(error, "pbe0", "PBE0", 1.0e-7_dp)
   end subroutine test_pbe0

   subroutine test_cluster(error)
      !! Three waters: with one block of orbital matrices for each pair and with all together
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: WATERS(3) = [1, 3, 5]
      type(trc_efp_potential_t), allocatable :: potentials(:)
      type(efp_charges_t) :: charges
      type(trc_efp_energy_options_t) :: options
      type(trc_efp_energy_t) :: energy, plain, pair
      type(error_t) :: err
      integer, allocatable :: type_of(:)
      real(dp), allocatable :: r(:, :)
      real(dp) :: exchange, dispersion, transfer, expected
      integer :: a, b

      call load(error, "pbe0", potentials, charges, type_of, r)
      if (allocated(error)) return
      options%timings = .false.
      call trc_efp_energy_compute(potentials(:1), type_of(WATERS), atoms_of(potentials, type_of, r, WATERS), plain, err, &
                                  options, charges)
      options%refined = .true.
      exchange = 0.0_dp
      dispersion = 0.0_dp
      transfer = 0.0_dp
      do b = 2, 3
         do a = 1, b - 1
            call trc_efp_energy_compute(potentials(:1), type_of(WATERS([a, b])), &
                                        atoms_of(potentials, type_of, r, WATERS([a, b])), pair, err, options, charges)
            exchange = exchange + pair%exchange_repulsion
            dispersion = dispersion + pair%dispersion
            transfer = transfer + pair%charge_transfer
         end do
      end do
      options%memory_bytes = 2000000
      call trc_efp_energy_compute(potentials(:1), type_of(WATERS), atoms_of(potentials, type_of, r, WATERS), energy, err, &
                                  options, charges)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call check(error, abs(energy%exchange_repulsion - exchange) < 1.0e-13_dp .and. &
                 abs(energy%dispersion - dispersion) < 1.0e-13_dp .and. abs(energy%charge_transfer - transfer) < 1.0e-13_dp &
                 .and. exchange > 1.0e-4_dp, "a cluster is not the sum of its pairs")
      if (allocated(error)) return
      associate (c => options%refinement)
         expected = c%transfer*plain%charge_transfer - c%exchange_induction*energy%exchange_repulsion
      end associate
      call check(error, abs(energy%electrostatics - plain%electrostatics) < 1.0e-14_dp .and. &
                 abs(energy%charge_transfer - expected) < 1.0e-13_dp .and. &
                 abs(energy%total - (energy%electrostatics + energy%polarization + energy%exchange_repulsion + &
                                     energy%dispersion_e6 + energy%dispersion_e8 + energy%charge_transfer)) < 1.0e-14_dp, &
                 "the energy is not made of its terms")
   end subroutine test_cluster

   subroutine test_refusals(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_efp_potential_t), allocatable :: potentials(:)
      type(efp_charges_t) :: charges
      type(trc_efp_energy_options_t) :: options
      type(trc_efp_energy_t) :: energy
      type(error_t) :: err
      integer, allocatable :: type_of(:)
      real(dp), allocatable :: r(:, :)
      call load(error, "", potentials, charges, type_of, r)
      if (allocated(error)) return
      options%refined = .true.
      r = atoms_of(potentials, type_of, r, [1, 3])
      call trc_efp_energy_compute(potentials(:1), [1, 1], r, energy, err, options)
      call check(error, index(err%get_message(), "needs the orbitals and densities") > 0, "no orbitals: "//err%get_message())
      if (allocated(error)) return
      call err%clear()
      potentials(1)%has_quadquad = .false.
      call trc_efp_energy_compute(potentials(:1), [1, 1], r, energy, err, options, charges)
      call check(error, index(err%get_message(), "lacks some") > 0, "no quadrupole tensors: "//err%get_message())
   end subroutine test_refusals

end module check_efp_refined_suite

program check_efp_refined
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite
   use trc_api, only: trc_bind_device
   use check_efp_refined_suite, only: collect_efp_refined
   implicit none
   integer :: stat, dev

   dev = trc_bind_device(0)
   stat = 0
   call run_testsuite(collect_efp_refined, error_unit, stat, parallel=.false.)
   if (stat > 0) then
      write (error_unit, "(i0, a)") stat, " test(s) failed"
      error stop 1
   end if
end program check_efp_refined
