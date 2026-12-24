module check_efp_energy_suite
   !!
   !! The EFP2 interaction energy of placed fragments (src/solvation/efp/) from the potentials in test/efp/, no SCF:
   !!  1. two waters 3.0 Angstrom apart, every term against metalquicha's (pyscf_refs/efp_energy_*.ref), and the three
   !!     dispersion orders against the numbers metalquicha's own test holds, which it checked on GAMESS;
   !!  2. four waters and two ammonias in arbitrary orientations against metalquicha's: turned potentials, two bases, one
   !!     with an f shell, pairs of unlike potentials and pairs too far apart to overlap;
   !!  3. the same system turned as a whole, and computed in blocks of one or a few pairs, gives the same terms;
   !!  4. the damped polarisation against a dense solve;
   !!  5. terms whose data a potential lacks are left out and reported;
   !!  6. a single fragment, and what is refused;
   !!  7. a best fit of distorted fragments gives the energy of the undistorted ones.
   !! test/efp/water.efp is `terco --make-efp` of water in 6-31G*, at the geometry of metalquicha's test_mqc_czt_efp_energy;
   !! ammonia.efp the same of ammonia in 6-31G with a d (0.8) and an f (1.0) shell on nitrogen. Run from test/.
   !!
   use pic_types, only: dp, int64
   use pic_strings, only: to_string
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use pyscf_ref_io, only: ref_require, ref_close, ref_read_real
   use trc_efp_energy, only: trc_efp_energy_t, trc_efp_energy_options_t, trc_efp_energy_compute
   use trc_efp_potential, only: trc_efp_potential_t
   use trc_efp_read, only: trc_efp_read_file
   use trc_efp_system, only: efp_system_assign
   use trc_error, only: error_t
   use trc_test_basis, only: read_xyz
   implicit none
   private
   public :: collect_efp_energy

   integer, parameter :: NT = 6
   character(len=14), parameter :: TERM(NT) = [character(len=14) :: "ELECTROSTATICS", "POLARIZATION", "REPULSION", &
                                               "DISPERSION", "TRANSFER", "TOTAL"]
   real(dp), parameter :: TOL = 1.0e-10_dp
      !! Eh. The largest difference to metalquicha is 4e-12; the rest is room for a device's order of summation.
   character(len=*), parameter :: DIMER = "water_dimer", MIXED = "water_ammonia"

contains

   subroutine collect_efp_energy(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("EFP2 water dimer: every term matches metalquicha, dispersion orders GAMESS", test_dimer), &
                  new_unittest("EFP2 water and ammonia, turned fragments: every term matches metalquicha", test_mixed), &
                  new_unittest("EFP2 energy does not change when the system turns", test_turned), &
                  new_unittest("EFP2 energy in small blocks of pairs", test_blocks), &
                  new_unittest("EFP2 damped polarization matches a dense solve", test_damped), &
                  new_unittest("EFP2 terms without data are left out", test_missing), &
                  new_unittest("EFP2 energy of one fragment is zero", test_single), &
                  new_unittest("EFP2 best fit of distorted fragments", test_best_fit), &
                  new_unittest("EFP2 refusals", test_refusals) &
                  ]
   end subroutine collect_efp_energy

   subroutine load(error, name, potentials, type_of, r)
      !! Both potentials and the geometry, cut into fragments
      type(error_type), allocatable, intent(out) :: error
      character(len=*), intent(in) :: name
      type(trc_efp_potential_t), allocatable, intent(out) :: potentials(:)
      integer, allocatable, intent(out) :: type_of(:)
      real(dp), allocatable, intent(out) :: r(:, :)
      type(error_t) :: err
      integer, allocatable :: z(:)
      integer :: natm
      allocate (potentials(2))
      call trc_efp_read_file("efp/water.efp", potentials(1), err)
      call trc_efp_read_file("efp/ammonia.efp", potentials(2), err)
      call read_xyz("efp/"//name//".xyz", natm, z, r)
      if (.not. err%has_error()) call efp_system_assign(potentials, z, r, type_of, err)
      call check(error,.not. err%has_error(), "the potentials do not load: "//err%get_message())
   end subroutine load

   subroutine energy_of(error, name, energy, options, turned)
      type(error_type), allocatable, intent(out) :: error
      character(len=*), intent(in) :: name
      type(trc_efp_energy_t), intent(out) :: energy
      type(trc_efp_energy_options_t), intent(in), optional :: options
      logical, intent(in), optional :: turned
         !! Turn and shift the whole system first
      type(trc_efp_potential_t), allocatable :: potentials(:)
      type(error_t) :: err
      integer, allocatable :: type_of(:)
      real(dp), allocatable :: r(:, :)
      real(dp) :: a(3, 3), b(3, 3)
      call load(error, name, potentials, type_of, r)
      if (allocated(error)) return
      if (present(turned)) then
         a = reshape([cos(0.7_dp), sin(0.7_dp), 0.0_dp, -sin(0.7_dp), cos(0.7_dp), 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp], [3, 3])
         b = reshape([1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, cos(1.9_dp), sin(1.9_dp), 0.0_dp, -sin(1.9_dp), cos(1.9_dp)], [3, 3])
         r = matmul(matmul(a, b), r) + 1.5_dp
      end if
      call trc_efp_energy_compute(potentials, type_of, r, energy, err, options)
      call check(error,.not. err%has_error(), name//": "//err%get_message())
   end subroutine energy_of

   pure function terms(energy) result(v)
      type(trc_efp_energy_t), intent(in) :: energy
      real(dp) :: v(NT)
      v = [energy%electrostatics, energy%polarization, energy%exchange_repulsion, energy%dispersion, &
           energy%charge_transfer, energy%total]
   end function terms

   subroutine against_reference(error, name, energy)
      type(error_type), allocatable, intent(out) :: error
      character(len=*), intent(in) :: name
      type(trc_efp_energy_t), intent(in) :: energy
      real(dp) :: got(NT), want
      integer :: u, k
      got = terms(energy)
      call ref_require("efp_energy_"//name//".ref", u)
      do k = 1, NT
         call ref_read_real(u, trim(TERM(k)), want)
         if (.not. allocated(error)) call check(error, got(k), want, thr=TOL, message=name//": "//trim(TERM(k)))
      end do
      call ref_close(u)
   end subroutine against_reference

   subroutine same_terms(error, got, want, what)
      type(error_type), allocatable, intent(out) :: error
      type(trc_efp_energy_t), intent(in) :: got, want
      character(len=*), intent(in) :: what
      real(dp) :: a(NT), b(NT)
      integer :: k
      a = terms(got)
      b = terms(want)
      do k = 1, NT
         if (.not. allocated(error)) call check(error, a(k), b(k), thr=TOL, message=what//": "//trim(TERM(k)))
      end do
   end subroutine same_terms

   subroutine test_dimer(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_efp_energy_t) :: energy
      ! Ten decimals, from the test_mqc_czt_efp_energy of metalquicha
      real(dp), parameter :: E6 = -0.0005163981_dp, E7 = 0.0000598618_dp, E8 = -0.0001143337_dp, PRINTED = 1.0e-9_dp
      call energy_of(error, DIMER, energy)
      if (.not. allocated(error)) call against_reference(error, DIMER, energy)
      if (.not. allocated(error)) call check(error, energy%dispersion_e6, E6, thr=PRINTED, message="E6")
      if (.not. allocated(error)) call check(error, energy%dispersion_e7, E7, thr=PRINTED, message="E7")
      if (.not. allocated(error)) call check(error, energy%dispersion_e8, E8, thr=PRINTED, message="E8")
   end subroutine test_dimer

   subroutine test_mixed(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_efp_energy_t) :: energy
      integer, parameter :: PAIRS = 15
      call energy_of(error, MIXED, energy)
      if (.not. allocated(error)) call against_reference(error, MIXED, energy)
      if (.not. allocated(error)) call check(error, energy%close_pairs > 0 .and. energy%close_pairs < PAIRS, &
                                             "some pairs overlap and some do not, got "//to_string(energy%close_pairs))
   end subroutine test_mixed

   subroutine test_turned(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_efp_energy_t) :: energy, turned
      call energy_of(error, MIXED, energy)
      if (.not. allocated(error)) call energy_of(error, MIXED, turned, turned=.true.)
      if (.not. allocated(error)) call same_terms(error, turned, energy, "turned")
   end subroutine test_turned

   subroutine test_blocks(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_efp_energy_t) :: whole, split
      type(trc_efp_energy_options_t) :: options
      call energy_of(error, MIXED, whole)
      if (allocated(error)) return
      ! A pair here takes 57 to 119 kB: this holds one or two.
      options%memory_bytes = 150000_int64
      call energy_of(error, MIXED, split, options)
      if (.not. allocated(error)) call check(error, whole%blocks == 1 .and. split%blocks > 2, "blocks: "// &
                                             to_string(whole%blocks)//" and "//to_string(split%blocks))
      if (.not. allocated(error)) call same_terms(error, split, whole, "in blocks")
   end subroutine test_blocks

   subroutine test_damped(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_efp_energy_t) :: energy
      type(trc_efp_energy_options_t) :: options
      real(dp) :: skipped, want
      integer :: u, k
      call ref_require("efp_energy_"//MIXED//".ref", u)
      do k = 1, NT
         call ref_read_real(u, trim(TERM(k)), skipped)
      end do
      call ref_read_real(u, "DAMPING", options%induction%damping)
      call ref_read_real(u, "POLARIZATION_DAMPED", want)
      call ref_close(u)
      call energy_of(error, MIXED, energy, options)
      if (.not. allocated(error)) call check(error, energy%polarization, want, thr=TOL, message="damped polarization")
   end subroutine test_damped

   subroutine test_missing(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_efp_potential_t), allocatable :: potentials(:)
      type(trc_efp_energy_t) :: full, part
      type(error_t) :: err
      integer, allocatable :: type_of(:)
      real(dp), allocatable :: r(:, :)
      call load(error, MIXED, potentials, type_of, r)
      if (allocated(error)) return
      call trc_efp_energy_compute(potentials, type_of, r, full, err)
      potentials(2)%has_dipquad = .false.
      potentials(2)%has_transfer = .false.
      call trc_efp_energy_compute(potentials, type_of, r, part, err)
      call check(error,.not. (err%has_error() .or. part%has_e7 .or. part%has_transfer) .and. part%has_e8, &
                 "what is left out: "//err%get_message())
      if (.not. allocated(error)) call check(error, part%total, full%total - full%dispersion_e7 - full%charge_transfer, &
                                             thr=TOL, message="the total without E7 and charge transfer")
      if (allocated(error)) return
      potentials(1)%has_overlap = .false.
      call trc_efp_energy_compute(potentials, type_of, r, part, err)
      call check(error,.not. (err%has_error() .or. part%has_repulsion .or. part%has_e6), "no overlap: "//err%get_message())
      if (.not. allocated(error)) call check(error, part%total, full%electrostatics + full%polarization, thr=TOL, &
                                             message="the total without any overlap")
   end subroutine test_missing

   subroutine test_single(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_efp_potential_t), allocatable :: potentials(:)
      type(trc_efp_energy_t) :: energy
      type(error_t) :: err
      integer, allocatable :: type_of(:)
      real(dp), allocatable :: r(:, :)
      call load(error, DIMER, potentials, type_of, r)
      if (allocated(error)) return
      call trc_efp_energy_compute(potentials, type_of(:1), r(:, :3), energy, err)
      call check(error,.not. err%has_error() .and. maxval(abs(terms(energy))) < tiny(1.0_dp), "one fragment")
   end subroutine test_single

   subroutine test_best_fit(error)
      !! Two atoms of a fragment moved by the same length towards each other: no force and no torque on the fragment, so its
      !! best fit is where it was, and every energy is the reference's. Three atoms' frames would turn it.
      type(error_type), allocatable, intent(out) :: error
      type(trc_efp_potential_t), allocatable :: potentials(:)
      type(trc_efp_energy_options_t) :: options
      type(trc_efp_energy_t) :: energy
      type(error_t) :: err
      integer, allocatable :: type_of(:)
      real(dp), allocatable :: r(:, :)
      real(dp), parameter :: MOVE = 0.1_dp
      real(dp) :: along(3)
      integer :: f, first, last
      call load(error, MIXED, potentials, type_of, r)
      if (allocated(error)) return
      first = 1
      do f = 1, size(type_of)
         last = first + potentials(type_of(f))%n_atoms - 1
         along = r(:, last) - r(:, first)
         along = MOVE*along/norm2(along)
         r(:, first) = r(:, first) + along
         r(:, last) = r(:, last) - along
         first = last + 1
      end do
      call trc_efp_energy_compute(potentials, type_of, r, energy, err)
      call check(error, err%has_error(), "distorted fragments must be refused without the best fit")
      call err%clear()
      options%best_fit = .true.
      call trc_efp_energy_compute(potentials, type_of, r, energy, err, options)
      if (.not. allocated(error)) call check(error,.not. err%has_error(), err%get_message())
      if (.not. allocated(error)) call against_reference(error, MIXED, energy)
      ! Two of a water's three atoms are off by MOVE; ammonia has four.
      if (.not. allocated(error)) call check(error, energy%worst_misfit, MOVE*sqrt(2.0_dp/3.0_dp), thr=1.0e-8_dp, &
                                             message="largest misfit")
      if (.not. allocated(error)) call check(error, energy%mean_misfit, MOVE*(4.0_dp*sqrt(2.0_dp/3.0_dp) + 2.0_dp*sqrt(0.5_dp)) &
                                             /6.0_dp, thr=1.0e-8_dp, message="mean misfit")
   end subroutine test_best_fit

   subroutine test_refusals(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_efp_potential_t), allocatable :: potentials(:)
      type(trc_efp_potential_t) :: potential
      type(trc_efp_energy_options_t) :: options
      type(trc_efp_energy_t) :: energy
      type(error_t) :: err
      integer, allocatable :: type_of(:), none(:)
      real(dp), allocatable :: r(:, :), bent(:, :)
      integer, parameter :: OXYGEN = 8, HYDROGEN = 1
      call load(error, DIMER, potentials, type_of, r)
      if (allocated(error)) return

      bent = r
      bent(2, 5) = bent(2, 5) + 0.01_dp
      call trc_efp_energy_compute(potentials, type_of, bent, energy, err)
      call said(err, "a fragment is rigid", "a stretched bond")

      bent = r
      bent(:, 4:6) = r(:, 1:3)
      call trc_efp_energy_compute(potentials, type_of, bent, energy, err)
      call said(err, "induced dipoles did not converge", "two fragments in one place")

      ! A hydrogen on the other side of its oxygen, three times as far out
      bent = r
      bent(:, 5) = r(:, 4) - 2.0_dp*(r(:, 5) - r(:, 4))
      options%best_fit = .true.
      call trc_efp_energy_compute(potentials, type_of, bent, energy, err, options)
      call said(err, "another conformer", "a geometry too far for a best fit")
      options%best_fit = .false.

      options%memory_bytes = 1000_int64
      call trc_efp_energy_compute(potentials, type_of, r, energy, err, options)
      call said(err, "device memory", "a limit smaller than one pair")

      call efp_system_assign(potentials, [OXYGEN, HYDROGEN, HYDROGEN, HYDROGEN, OXYGEN, HYDROGEN], r, none, err)
      call said(err, "atoms from number 4 on", "atoms in another order")

      call trc_efp_read_file("efp/water_dimer.xyz", potential, err)
      call said(err, "COORDINATES", "a file that is no potential")

   contains

      subroutine said(status, reason, what)
         !! `status` must hold an error that says `reason`; it is cleared for the next case
         type(error_t), intent(inout) :: status
         character(len=*), intent(in) :: reason, what
         if (.not. allocated(error)) call check(error, status%has_error() .and. index(status%get_message(), reason) > 0, &
                                                what//" must be refused with '"//reason//"', got: "//status%get_message())
         call status%clear()
      end subroutine said

   end subroutine test_refusals

end module check_efp_energy_suite

program check_efp_energy
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite
   use trc_api, only: trc_bind_device
   use check_efp_energy_suite, only: collect_efp_energy
   implicit none
   integer :: stat, dev

   dev = trc_bind_device(0)
   stat = 0
   call run_testsuite(collect_efp_energy, error_unit, stat, parallel=.false.)
   if (stat > 0) then
      write (error_unit, "(i0, a)") stat, " test(s) failed"
      error stop 1
   end if
end program check_efp_energy
