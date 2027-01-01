module check_efp_density_suite
   !! Fragments as fitted charge densities (trc_efp_density, trc_efp_density_fit).
   !!
   !! Against pyscf (test/pyscf_refs/efp_quantum_water_ammonia.ref, gen_efp_quantum of generate.py): the electrostatic energy
   !! of six pairs of test/efp/water_ammonia.xyz, three of them in contact, from the exact integrals over the
   !! molecules' Hartree-Fock and PBE0 densities. What is left is the error of the fit, which the kernel has no part in: that
   !! is tested on its own with Gaussians whose energy is known in closed form, and by turning a dimer as a whole.
   use, intrinsic :: iso_fortran_env, only: error_unit
   use pic_strings, only: to_string
   use pic_types, only: dp
   use testdrive, only: new_unittest, unittest_type, error_type, check, skip_test
   use pyscf_ref_io, only: ref_require, ref_read_vector, ref_read_real, ref_close
   use trc_basis_types, only: trc_basis_t
   use trc_constants, only: PI
   use trc_efp_density, only: efp_density_t, efp_density_system_t, efp_charges_t, efp_density_from_fit, efp_density_place, &
                              efp_density_energies, efp_density_charges, DENSITY_LMAX
   use trc_efp_energy, only: trc_efp_energy_t, trc_efp_energy_options_t, trc_efp_energy_compute
   use trc_efp_potential, only: trc_efp_potential_t
   use trc_efp_quantum_pair, only: efp_quantum_pair_correlate, efp_quantum_pair_options_t
   use trc_efp_read, only: trc_efp_read_file
   use trc_efp_system, only: efp_system_assign
   use trc_error, only: error_t
   use trc_integrals, only: trc_df_2c
   use trc_test_basis, only: read_xyz
   implicit none
   private
   public :: collect_efp_density

   character(len=*), parameter :: REF = "efp_quantum_water_ammonia.ref", FITTING = "basis_sets/def2-universal-jkfit.json"
   integer, parameter :: PAIRS(2, 6) = reshape([1, 2, 1, 3, 3, 5, 1, 6, 2, 6, 4, 6], [2, 6])
   real(dp), parameter :: KCAL = 627.5094740631_dp

contains

   subroutine collect_efp_density(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("the Coulomb energy of single functions, s to g, vs the integrals", test_functions), &
                  new_unittest("a dimer turned as a whole", test_turned), &
                  new_unittest("fitted Hartree-Fock densities vs exact electrostatics", test_hartree_fock), &
                  new_unittest("fitted PBE0 densities vs exact electrostatics", test_pbe0), &
                  new_unittest("the EFP2 energy with densities, waters near and far", test_energy), &
                  new_unittest("refusals", test_refusals) &
                  ]
   end subroutine collect_efp_density

   subroutine two_centres(aux)
      !! One contracted shell of every l up to the highest on each of two atoms without charge
      type(trc_basis_t), intent(out) :: aux
      integer, parameter :: N = DENSITY_LMAX + 1
      real(dp) :: e(2, 2*N), c(2, 2*N), r(3, 2*N), centre(3, 2)
      integer :: l
      centre = reshape([0.1_dp, -0.3_dp, 0.2_dp, 1.4_dp, 0.9_dp, -1.7_dp], [3, 2])
      do l = 0, DENSITY_LMAX
         e(:, l + 1) = [1.3_dp + 0.2_dp*l, 0.4_dp]
         e(:, N + l + 1) = [0.9_dp, 0.35_dp + 0.1_dp*l]
         c(:, l + 1) = [0.7_dp, 0.3_dp]
         c(:, N + l + 1) = [-0.4_dp, 0.8_dp]
         r(:, l + 1) = centre(:, 1)
         r(:, N + l + 1) = centre(:, 2)
      end do
      call aux%build(2*N, [(l, l=0, DENSITY_LMAX), (l, l=0, DENSITY_LMAX)], [(2, l=1, 2*N)], e, c, r, 2, &
                     [0.0_dp, 0.0_dp], centre, 2)
   end subroutine two_centres

   subroutine test_functions(error)
      !! Each function of one atom with each of the other: two "molecules" of one atom, against terco's (P|Q)
      type(error_type), allocatable, intent(out) :: error
      type(trc_basis_t) :: aux
      type(efp_density_t) :: both, one(2)
      type(efp_density_system_t) :: system
      type(error_t) :: err
      real(dp), allocatable :: metric(:, :), c(:)
      real(dp) :: energy(1), worst, largest
      integer :: p, q, half
      call two_centres(aux)
      call aux%to_device()
      allocate (metric(aux%nao, aux%nao), c(aux%nao))
      !$acc enter data create(metric)
      call trc_df_2c(aux, metric)
      !$acc update self(metric)
      !$acc exit data delete(metric)
      half = aux%nao/2
      worst = 0.0_dp
      largest = 0.0_dp
      do q = half + 1, aux%nao
         do p = 1, half
            c = 0.0_dp
            c(p) = 1.0_dp
            c(q) = 1.0_dp
            call efp_density_from_fit(aux, c, both)
            one(1) = atom_part(both, 1)
            one(2) = atom_part(both, 2)
            call efp_density_place(one, [1, 2], both%points, system, err)
            call efp_density_energies(system, reshape([1, 2], [2, 1]), energy)
            call system%release()
            worst = max(worst, abs(energy(1) - metric(p, q)))
            largest = max(largest, abs(metric(p, q)))
         end do
      end do
      call aux%release()
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call check(error, worst < 1.0e-12_dp*largest .and. largest > 1.0e-2_dp, "(P|Q) "//to_string(worst, "es10.2")// &
                 " of "//to_string(largest, "es10.2"))
   end subroutine test_functions

   function atom_part(density, atom) result(part)
      !! The sites of one atom as a molecule of their own
      type(efp_density_t), intent(in) :: density
      integer, intent(in) :: atom
      type(efp_density_t) :: part
      integer, allocatable :: rows(:)
      integer :: s
      rows = pack([(s, s=1, density%n_sites)], density%atom == atom)
      part%n_atoms = 1
      part%n_sites = size(rows)
      part%points = density%points(:, atom:atom)
      part%atom = [(1, s=1, size(rows))]
      part%rank = density%rank(rows)
      part%exponent = density%exponent(rows)
      part%hermite = density%hermite(:, rows)
   end function atom_part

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

   subroutine fitted_energies(error, functional, turn, first, energy)
      type(error_type), allocatable, intent(out) :: error
      character(len=*), intent(in) :: functional
      real(dp), intent(in) :: turn(3, 3)
         !! Of the whole system, before a shift
      integer, intent(in) :: first
         !! 2 for the waters only: ammonia's basis has an f shell
      real(dp), intent(out) :: energy(6)
      type(trc_efp_potential_t), allocatable :: potentials(:)
      type(trc_efp_potential_t), allocatable :: corrected(:)
      type(efp_charges_t) :: charges
      type(efp_density_system_t) :: system
      type(efp_quantum_pair_options_t) :: options
      type(error_t) :: err
      integer, allocatable :: type_of(:)
      real(dp), allocatable :: r(:, :)
      integer :: k
      energy = 0.0_dp
      call load(error, potentials, type_of, r)
      if (allocated(error)) return
      r = matmul(turn, r)
      do k = 1, size(r, 2)
         r(:, k) = r(:, k) + [1.0_dp, -2.0_dp, 0.5_dp]
      end do
      options%functional = functional
      options%fitting_basis = FITTING
      call efp_quantum_pair_correlate(potentials(:3 - first), options, corrected, err, charges)
      if (.not. err%has_error() .and. first == 1) then
         call efp_density_place(charges%densities, type_of, r, system, err)
         if (.not. err%has_error()) call efp_density_energies(system, PAIRS, energy)
      else if (.not. err%has_error()) then
         call water_energies(charges%densities, type_of, potentials%n_atoms, r, energy, err)
      end if
      call system%release()
      call check(error,.not. err%has_error(), err%get_message())
   end subroutine fitted_energies

   subroutine water_energies(densities, type_of, n_atoms, r, energy, err)
      !! The pairs of two waters, one after another
      type(efp_density_t), intent(in) :: densities(:)
      integer, intent(in) :: type_of(:), n_atoms(:)
      real(dp), intent(in) :: r(:, :)
      real(dp), intent(inout) :: energy(6)
      type(error_t), intent(inout) :: err
      type(efp_density_system_t) :: system
      integer :: k, side, at(2)
      do k = 1, 6
         if (any(type_of(PAIRS(:, k)) /= 1)) cycle
         at = [(sum(n_atoms(type_of(:PAIRS(side, k) - 1))), side=1, 2)]
         call efp_density_place(densities, [1, 1], reshape([r(:, at(1) + 1:at(1) + 3), r(:, at(2) + 1:at(2) + 3)], [3, 6]), &
                                system, err)
         if (err%has_error()) return
         call efp_density_energies(system, reshape([1, 2], [2, 1]), energy(k:k))
         call system%release()
      end do
   end subroutine water_energies

   subroutine read_exact(tag, want)
      !! Of the six PAIRS, Hartree
      character(len=*), intent(in) :: tag
      real(dp), intent(out) :: want(6)
      real(dp) :: unused(3), value
      character(len=*), parameter :: REALS(6) = [character(len=17) :: "A1", "A2", "DISPERSION_E6", "DISPERSION_E8", &
                                                 "INDUCTION_DAMPING", "INDUCTION"]
      character(len=*), parameter :: VECTORS(4) = [character(len=11) :: "FROZEN", "RELAXED", "CORRELATION", "CHANGE"]
      integer :: u, k
      call ref_require(REF, u)
      do k = 1, size(VECTORS)
         call ref_read_vector(u, trim(VECTORS(k)), 3, unused)
      end do
      do k = 1, size(REALS)
         call ref_read_real(u, trim(REALS(k)), value)
      end do
      call ref_read_vector(u, "ELECTROSTATICS", 6, want)
      if (tag /= "ELECTROSTATICS") call ref_read_vector(u, tag, 6, want)
      call ref_close(u)
   end subroutine read_exact

   subroutine against_exact(error, functional, tag, bound)
      type(error_type), allocatable, intent(out) :: error
      character(len=*), intent(in) :: functional, tag
      real(dp), intent(in) :: bound
         !! kcal/mol
      real(dp) :: energy(6), want(6), off(6)
      real(dp), parameter :: UNIT(3, 3) = reshape([1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp], [3, 3])
      call read_exact(tag, want)
      call fitted_energies(error, functional, UNIT, merge(1, 2, TRC_LMAX >= 3), energy)
      if (allocated(error)) return
      off = merge(KCAL*(energy - want), 0.0_dp, abs(energy) > 0.0_dp)
      write (error_unit, "(a, 6f9.4)") "  exact, kcal/mol ", KCAL*want
      write (error_unit, "(a, 6f9.4)") "  fit less exact  ", off
      call check(error, count(abs(energy) > 0.0_dp) >= 3 .and. maxval(abs(off)) < bound, "electrostatics off by "// &
                 to_string(maxval(abs(off)), "f8.4")//" kcal/mol")
   end subroutine against_exact

   subroutine test_hartree_fock(error)
      type(error_type), allocatable, intent(out) :: error
      call against_exact(error, "", "ELECTROSTATICS", 0.1_dp)
   end subroutine test_hartree_fock

   subroutine test_pbe0(error)
      type(error_type), allocatable, intent(out) :: error
      call against_exact(error, "pbe0", "ELECTROSTATICS_PBE0", 0.1_dp)
   end subroutine test_pbe0

   subroutine test_turned(error)
      type(error_type), allocatable, intent(out) :: error
      real(dp) :: energy(6), turned(6), unit(3, 3), turn(3, 3), axis(3), angle
      integer :: i, j
      unit = 0.0_dp
      do i = 1, 3
         unit(i, i) = 1.0_dp
      end do
      axis = [1.0_dp, 2.0_dp, -0.5_dp]/norm2([1.0_dp, 2.0_dp, -0.5_dp])
      angle = 0.3_dp*PI
      do i = 1, 3
         do j = 1, 3
            turn(i, j) = cos(angle)*unit(i, j) + (1.0_dp - cos(angle))*axis(i)*axis(j)
         end do
      end do
      turn(1, 2) = turn(1, 2) - sin(angle)*axis(3)
      turn(2, 1) = turn(2, 1) + sin(angle)*axis(3)
      turn(1, 3) = turn(1, 3) + sin(angle)*axis(2)
      turn(3, 1) = turn(3, 1) - sin(angle)*axis(2)
      turn(2, 3) = turn(2, 3) - sin(angle)*axis(1)
      turn(3, 2) = turn(3, 2) + sin(angle)*axis(1)
      call fitted_energies(error, "", unit, 2, energy)
      if (allocated(error)) return
      call fitted_energies(error, "", turn, 2, turned)
      if (allocated(error)) return
      call check(error, maxval(abs(energy - turned)) < 1.0e-10_dp .and. maxval(abs(energy)) > 1.0e-3_dp, &
                 "a turn changes the energy by "//to_string(maxval(abs(energy - turned)), "es10.2"))
   end subroutine test_turned

   subroutine test_energy(error)
      !! `trc_efp_energy_compute` with PBE0 densities: the electrostatics of a hydrogen bond and of two distant waters against
      !! the exact ones, the other terms as without them, and a cluster's as the sum over its dimers
      type(error_type), allocatable, intent(out) :: error
      type(trc_efp_potential_t), allocatable :: potentials(:), corrected(:)
      type(efp_charges_t) :: charges
      type(efp_quantum_pair_options_t) :: options
      type(trc_efp_energy_options_t) :: settings
      type(trc_efp_energy_t) :: energy, plain
      type(error_t) :: err
      integer, parameter :: NEAR = 2, FAR = 4
         !! Of PAIRS: the waters 1 and 3, 1 and 6
      integer, parameter :: AT(4) = [0, 7, 14, 17]
         !! The atoms before each water, the fragments 1, 3, 5 and 6
      integer, allocatable :: type_of(:)
      real(dp), allocatable :: r(:, :)
      real(dp) :: want(6), total
      integer :: a, b, near_pairs

      call read_exact("ELECTROSTATICS_PBE0", want)
      call load(error, potentials, type_of, r)
      if (allocated(error)) return
      options%fitting_basis = FITTING
      settings%timings = .false.
      call efp_quantum_pair_correlate(potentials(:1), options, corrected, err, charges)
      total = 0.0_dp
      near_pairs = 0
      do b = 2, 4
         do a = 1, b - 1
            call trc_efp_energy_compute(potentials(:1), [1, 1], waters([a, b]), energy, err, settings, charges)
            call trc_efp_energy_compute(potentials(:1), [1, 1], waters([a, b]), plain, err, settings)
            call check(error,.not. err%has_error(), err%get_message())
            if (allocated(error)) return
            total = total + energy%electrostatics
            near_pairs = near_pairs + energy%density_pairs
            call check(error, abs((energy%total - energy%electrostatics) - (plain%total - plain%electrostatics)) < 1.0e-12_dp &
                       .and. abs(energy%electrostatics - plain%electrostatics) > 1.0e-7_dp, "the other terms changed")
            if (allocated(error)) return
            if (a /= 1 .or. b == 3) cycle
            associate (exact => want(merge(NEAR, FAR, b == 2)))
               call check(error, energy%density_pairs == merge(1, 0, b == 2) .and. &
                          abs(energy%electrostatics - exact) < merge(1.0e-1_dp, 2.0e-3_dp, b == 2)/KCAL, "electrostatics "// &
                          to_string(KCAL*energy%electrostatics, "f10.4")//", exact "//to_string(KCAL*exact, "f10.4"))
               if (allocated(error)) return
            end associate
         end do
      end do
      call trc_efp_energy_compute(potentials(:1), [1, 1, 1, 1], waters([1, 2, 3, 4]), energy, err, settings, charges)
      call check(error, .not. err%has_error() .and. energy%density_pairs == near_pairs .and. &
                 abs(energy%electrostatics - total) < 1.0e-12_dp, "a cluster is not the sum of its dimers: "// &
                 to_string(energy%electrostatics - total, "es10.2"))
   contains
      function waters(which) result(x)
         integer, intent(in) :: which(:)
         real(dp) :: x(3, 3*size(which))
         integer :: i
         do i = 1, size(which)
            x(:, 3*i - 2:3*i) = r(:, AT(which(i)) + 1:AT(which(i)) + 3)
         end do
      end function waters
   end subroutine test_energy

   subroutine test_refusals(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_efp_potential_t), allocatable :: potentials(:)
      type(trc_efp_potential_t), allocatable :: corrected(:)
      type(efp_charges_t) :: charges
      type(efp_quantum_pair_options_t) :: options
      type(error_t) :: err
      integer, allocatable :: type_of(:)
      real(dp), allocatable :: r(:, :)
      call load(error, potentials, type_of, r)
      if (allocated(error)) return
      call efp_quantum_pair_correlate(potentials, options, corrected, err, charges)
      call check(error, index(err%get_message(), "need a Coulomb fitting basis") > 0, "no fitting basis: "//err%get_message())
   end subroutine test_refusals

end module check_efp_density_suite

program check_efp_density
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite
   use trc_api, only: trc_bind_device
   use check_efp_density_suite, only: collect_efp_density
   implicit none
   integer :: stat, dev

   dev = trc_bind_device(0)
   stat = 0
   call run_testsuite(collect_efp_density, error_unit, stat, parallel=.false.)
   if (stat > 0) then
      write (error_unit, "(i0, a)") stat, " test(s) failed"
      error stop 1
   end if
end program check_efp_density
