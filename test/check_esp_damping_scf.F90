module check_esp_damping_scf_suite
   !!
   !! The electrostatic damping fit (trc_esp_damping.F90) after terco's own
   !! SCF, against the two codes that write the .efp sections it fills:
   !!
   !!  * metalquicha's own fit of methanol in 6-31G*, 9 centres: its
   !!    multipoles, grid size, misfits and exponents, SCF and all;
   !!  * GAMESS's MAKEFP for water in 6-31G*: its multipoles, and its SCREEN2
   !!    and SCREEN exponents measured on this grid with this measure. GAMESS
   !!    searches differently and leaves midpoints where they do not matter, so
   !!    exponents are not compared one by one: this fit has to be as good;
   !!  * the pair screen of the potential against no screen.
   !!
   !! No pyscf here: the density of a fixed set of orbitals is compared to
   !! libcint in check_esp_damping.F90.
   !!
   use, intrinsic :: iso_fortran_env, only: output_unit
   use pic_types, only: dp
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use trc_api, only: trc_pairlist_t
   use trc_basis_json, only: trc_basis_from_json, trc_basis_json_overrides
   use trc_basis_types, only: trc_basis_t
   use trc_error, only: error_t
   use trc_esp_damping, only: trc_damping_centres_t, trc_damping_options_t, trc_damping_t, trc_damping_parameters, &
                              trc_damping_grid, trc_damping_potential, trc_damping_misfit, DAMP_EXPONENTIAL, DAMP_GAUSSIAN
   use trc_integrals, only: trc_pcm_potential
   use trc_scf_driver, only: trc_scf_options_t, trc_scf_result_t, trc_scf_run
   implicit none
   private
   public :: collect_esp_damping_scf_tests

   ! metalquicha: its geometry, the electrons' multipoles (charge, X Y Z, XX YY ZZ XY XZ YZ), then its fit
   real(dp), parameter :: METHANOL_R(3, 6) = reshape([ &
                          -0.0882502100200_dp, 1.2547781467515_dp, 0.0_dp, &
                          -0.0882502100200_dp, -1.4324124024663_dp, 0.0_dp, &
                          -2.0535653796308_dp, 1.8441837250223_dp, 0.0_dp, &
                          1.6312115907770_dp, -1.9976294863419_dp, 0.0_dp, &
                          0.8275110699736_dp, 2.0248415425365_dp, 1.6799665247923_dp, &
                          0.8275110699736_dp, 2.0248415425365_dp, -1.6799665247923_dp], [3, 6])
   real(dp), parameter :: METHANOL_MOMENTS(10, 9) = reshape([ &
                          -5.5779053588898_dp, -0.3255234459484_dp, -0.6777034616308_dp, 0.0_dp, -4.0262113763669_dp, &
                          -3.2046230220034_dp, -4.5112962212449_dp, -0.1130862585407_dp, 0.0_dp, 0.0_dp, &
                          -8.4210275309602_dp, 0.3313330440138_dp, 0.2513661821279_dp, 0.0_dp, -4.0282916192369_dp, &
                          -3.8916881738197_dp, -4.6512786672895_dp, -0.1787669693847_dp, 0.0_dp, 0.0_dp, &
                          -0.7638360375744_dp, -0.0428146804840_dp, 0.0149103271968_dp, 0.0_dp, -0.4723888688232_dp, &
                          -0.4750857554685_dp, -0.4748439514528_dp, 0.0001105240230_dp, 0.0_dp, 0.0_dp, &
                          -0.3674544449243_dp, 0.0023820589145_dp, 0.0007671488874_dp, 0.0_dp, -0.1874174181281_dp, &
                          -0.1858490350939_dp, -0.1872411138228_dp, -0.0002377688408_dp, 0.0_dp, 0.0_dp, &
                          -0.9748442601239_dp, 0.0681943438478_dp, 0.0625143073271_dp, 0.1283187636078_dp, -0.6062928285663_dp, &
                          -0.5994217023872_dp, -0.6366551515216_dp, -0.0117990026889_dp, -0.0226014459750_dp, -0.0232115003451_dp, &
                          -0.9748442601239_dp, 0.0681943438478_dp, 0.0625143073271_dp, -0.1283187636078_dp, -0.6062928285662_dp, &
                          -0.5994217023872_dp, -0.6366551515216_dp, -0.0117990026889_dp, 0.0226014459750_dp, 0.0232115003451_dp, &
                          -0.1971440116409_dp, -0.0024188056319_dp, -0.0209715001686_dp, 0.0_dp, 0.3096166281762_dp, &
                          0.4181550604745_dp, 0.2824234399082_dp, 0.0083416902132_dp, 0.0_dp, 0.0_dp, &
                          -0.2967934841229_dp, 0.2714842405935_dp, -0.0177193218531_dp, 0.0_dp, -0.1874211030652_dp, &
                          -0.1901802961123_dp, -0.1521175943142_dp, 0.0166994417933_dp, 0.0_dp, 0.0_dp, &
                          -0.4261506116397_dp, -0.3548174449649_dp, 0.0833189135288_dp, 0.0_dp, -0.1851382578233_dp, &
                          -0.1805413017418_dp, -0.1801972879010_dp, 0.0051901715664_dp, 0.0_dp, 0.0_dp], [10, 9])
   real(dp), parameter :: METHANOL_ALPHA(9, 2) = reshape([ &
                          1.599272382_dp, 2.086237407_dp, 2.061030239_dp, 2.394542995_dp, 1.971288828_dp, &
                          1.961132418_dp, 9.999997447_dp, 9.999997447_dp, 2.943624996_dp, &
                          0.723932617_dp, 1.061656317_dp, 0.967347688_dp, 1.244337066_dp, 1.025521575_dp, &
                          1.023257653_dp, 9.999997447_dp, 9.999997447_dp, 0.691400447_dp], [9, 2])
   real(dp), parameter :: METHANOL_RMS(2) = [1.3678085949_dp, 1.9984370898_dp]
   integer, parameter :: METHANOL_POINTS = 38589

   ! GAMESS: a MAKEFP run with $LOCAL Boys orbitals, VDWSCL 0.7
   real(dp), parameter :: WATER_R(3, 3) = reshape([ &
                          0.0_dp, 0.0_dp, 0.0_dp, &
                          0.0_dp, 0.0_dp, 1.8111133866_dp, &
                          1.7513980454_dp, 0.0_dp, -0.4535342371_dp], [3, 3])
   real(dp), parameter :: WATER_MOMENTS(10, 5) = reshape([ &
                          -8.4260635743_dp, 0.3169691003_dp, 0.0_dp, 0.2447837977_dp, &
                          -3.9967811389_dp, -4.6491806963_dp, -3.9084064712_dp, 0.0_dp, -0.1714521237_dp, 0.0_dp, &
                          -0.3578129197_dp, -0.0004303061_dp, 0.0_dp, 0.0031395276_dp, &
                          -0.1785881370_dp, -0.1786161244_dp, -0.1786353502_dp, 0.0_dp, 0.0001130884_dp, 0.0_dp, &
                          -0.3576657398_dp, 0.0029245913_dp, 0.0_dp, -0.0012022524_dp, &
                          -0.1782553605_dp, -0.1782965808_dp, -0.1783261459_dp, 0.0_dp, 0.0001096664_dp, 0.0_dp, &
                          -0.4224278524_dp, -0.0179871948_dp, 0.0_dp, -0.3593844720_dp, &
                          -0.1634341080_dp, -0.1754434567_dp, -0.1847248106_dp, 0.0_dp, -0.0000985319_dp, 0.0_dp, &
                          -0.4360299137_dp, -0.3524167407_dp, 0.0_dp, 0.0607076807_dp, &
                          -0.2003395033_dp, -0.1922155175_dp, -0.1924262543_dp, 0.0_dp, 0.0050897342_dp, 0.0_dp], [10, 5])
   real(dp), parameter :: WATER_ALPHA(5, 2) = reshape([ &
                          2.000219637_dp, 2.309470132_dp, 2.244595713_dp, 2.483327530_dp, 10.0_dp, &
                          1.057963185_dp, 1.977977585_dp, 0.898948277_dp, 0.638839545_dp, 10.0_dp], [5, 2])

contains

   subroutine collect_esp_damping_scf_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("methanol against metalquicha's fit", test_methanol), &
                  new_unittest("water is fitted as well as by GAMESS", test_gamess_water), &
                  new_unittest("the pair screen does not reach the potential", test_pair_screen) &
                  ]
   end subroutine collect_esp_damping_scf_tests

   subroutine test_methanol(error)
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: Z(6) = [6, 8, 1, 1, 1, 1]
      type(trc_basis_t) :: b
      type(trc_damping_t) :: damping
      type(trc_damping_centres_t) :: centres
      type(error_t) :: err
      real(dp), allocatable :: density(:, :)
      real(dp) :: worst
      call converged(Z, METHANOL_R, b, density, error)
      if (allocated(error)) return
      centres = centres_of(METHANOL_R, reshape([1, 0, 2, 0, 3, 0, 4, 0, 5, 0, 6, 0, 2, 1, 3, 1, 4, 2], [2, 9]), &
                           METHANOL_MOMENTS)
      call trc_damping_parameters(b, density, centres, damping, err)
      call b%release()
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call check(error, damping%n_points, METHANOL_POINTS, "number of grid points")
      if (allocated(error)) return
      worst = max(abs(damping%exponential%rms - METHANOL_RMS(1)), abs(damping%gaussian%rms - METHANOL_RMS(2)))
      ! Measured: 5e-11 kcal/mol, and exponents equal to the nine decimals above; two SCFs, so not to every digit
      call show("misfit against metalquicha, kcal/mol", worst)
      call check(error, worst < 1.0e-8_dp, "the misfit differs from metalquicha's by "//to_text(worst))
      if (allocated(error)) return
      worst = maxval(abs(damping%exponential%alpha - METHANOL_ALPHA(:, 1)))
      call show("exponential exponents", worst)
      call check(error, worst < 2.0e-5_dp, "an exponential exponent differs from metalquicha's by "//to_text(worst))
      if (allocated(error)) return
      worst = maxval(abs(damping%gaussian%alpha - METHANOL_ALPHA(:, 2)))
      call show("Gaussian exponents", worst)
      call check(error, worst < 2.0e-5_dp, "a Gaussian exponent differs from metalquicha's by "//to_text(worst))
   end subroutine test_methanol

   subroutine test_gamess_water(error)
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: Z(3) = [8, 1, 1]
      character(len=11), parameter :: NAMES(2) = ["exponential", "Gaussian   "]
      type(trc_basis_t) :: b
      type(trc_damping_t) :: damping
      type(trc_damping_centres_t) :: centres
      type(error_t) :: err
      real(dp), allocatable :: density(:, :), grid(:, :), v(:)
      real(dp) :: gamess(2), here(2), ones(5)
      integer :: k
      call converged(Z, WATER_R, b, density, error)
      if (allocated(error)) return
      centres = centres_of(WATER_R, reshape([1, 0, 2, 0, 3, 0, 2, 1, 3, 1], [2, 5]), WATER_MOMENTS)
      call trc_damping_parameters(b, density, centres, damping, err, trc_damping_options_t(max_sweeps=100))
      call trc_damping_grid(Z, centres, grid, err)
      call trc_damping_potential(b, density, grid, v, err)
      call b%release()
      do k = DAMP_EXPONENTIAL, DAMP_GAUSSIAN
         call trc_damping_misfit(centres, grid, v, k, WATER_ALPHA(:, k), gamess(k), err)
      end do
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      here = [damping%exponential%rms, damping%gaussian%rms]
      ones = damping%exponential%alpha - WATER_ALPHA(:, 1)
      call show("largest difference of an atom's exponential exponent", maxval(abs(ones(1:3))))
      do k = 1, 2
         call show("GAMESS's "//trim(NAMES(k))//" exponents, kcal/mol", gamess(k))
         call show("  and this fit's", here(k))
         call check(error, damping%exponential%converged .and. damping%gaussian%converged, "a fit did not converge")
         if (allocated(error)) return
         call check(error, here(k) <= gamess(k), trim(NAMES(k))//": GAMESS's exponents fit better, "// &
                    to_text(gamess(k))//" against "//to_text(here(k)))
         if (allocated(error)) return
      end do
   end subroutine test_gamess_water

   subroutine test_pair_screen(error)
      !! Three waters in a row, 12 Bohr apart, so that there are pairs to drop. PAIR_THRESH in trc_esp_damping.F90 quotes
      !! the number printed here.
      type(error_type), allocatable, intent(out) :: error
      real(dp), parameter :: STEP(3) = [12.0_dp, 0.0_dp, 0.0_dp]
      integer, parameter :: Z(9) = [8, 1, 1, 8, 1, 1, 8, 1, 1]
      type(trc_basis_t) :: b
      type(trc_pairlist_t) :: pairs, kept
      type(trc_damping_centres_t) :: centres
      type(error_t) :: err
      real(dp), allocatable :: density(:, :), grid(:, :), thin(:, :), v(:), whole(:), zeta(:)
      real(dp) :: r(3, 9), worst
      integer :: k
      do k = 1, 9
         r(:, k) = WATER_R(:, mod(k - 1, 3) + 1) + STEP*real((k - 1)/3, dp)
      end do
      call converged(Z, r, b, density, error)
      if (allocated(error)) return
      ! Of the multipoles only their number matters: this is about the potential.
      centres = centres_of(r, reshape([1, 0, 5, 0, 7, 0], [2, 3]), WATER_MOMENTS(:, 1:3))
      call trc_damping_grid(Z, centres, grid, err)
      ! Through a second array: nvfortran 26.9 gets `grid = grid(:, ::5)` wrong.
      thin = grid(:, ::5)
      call move_alloc(thin, grid)
      call trc_damping_potential(b, density, grid, v, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      allocate (whole(size(v)))
      allocate (zeta(size(v)), source=1.0e150_dp)
      call kept%build(b, 1.0e-13_dp)
      call pairs%build(b, 0.0_dp)
      write (output_unit, "(a,i0,a,i0)") "  shell pairs kept: ", kept%npair, " of ", pairs%npair
      call check(error, kept%npair < pairs%npair, "nothing to screen")
      call kept%release()
      call pairs%to_device()
      !$acc enter data copyin(density, grid, zeta) create(whole)
      call trc_pcm_potential(b, pairs, size(v), grid, zeta, density, whole)
      !$acc update self(whole)
      !$acc exit data delete(density, grid, zeta, whole)
      call pairs%release()
      call b%release()
      worst = maxval(abs(v + whole))
      call show("effect of the pair screen, Eh/e", worst)
      call check(error, worst < 1.0e-11_dp, "the pair screen changes the potential by "//to_text(worst))
   end subroutine test_pair_screen

   pure function centres_of(r, atoms, moments) result(centres)
      real(dp), intent(in) :: r(:, :), moments(:, :)
      integer, intent(in) :: atoms(:, :)
      type(trc_damping_centres_t) :: centres
      integer :: k
      centres%atoms = atoms
      allocate (centres%points(3, size(atoms, 2)))
      do k = 1, size(atoms, 2)
         centres%points(:, k) = r(:, atoms(1, k))
         if (atoms(2, k) > 0) centres%points(:, k) = 0.5_dp*(centres%points(:, k) + r(:, atoms(2, k)))
      end do
      centres%electronic = moments(1, :)
      centres%dipole = moments(2:4, :)
      centres%quadrupole = moments(5:10, :)
   end function centres_of

   subroutine converged(z, r, b, density, error)
      !! The RHF/6-31G* density, unpruned as metalquicha takes the basis, `b` left on the device
      integer, intent(in) :: z(:)
      real(dp), intent(in) :: r(:, :)
      type(trc_basis_t), intent(out) :: b
      real(dp), allocatable, intent(out) :: density(:, :)
      type(error_type), allocatable, intent(out) :: error
      type(trc_scf_options_t) :: opts
      type(trc_scf_result_t) :: res
      type(error_t) :: err
      call trc_basis_from_json("basis_sets/6-31gs.json", size(z), z, r, b, err, &
                               overrides=trc_basis_json_overrides(prune=.false.))
      call check(error,.not. err%has_error(), "basis: "//err%get_message())
      if (allocated(error)) return
      call b%to_device()
      opts%conv_energy = 1.0e-12_dp
      opts%conv_diis = 1.0e-10_dp
      opts%max_iteration = 200
      call trc_scf_run(b, sum(z)/2, sum(z)/2, opts, res)
      call check(error, res%converged, "the SCF did not converge")
      if (allocated(error)) return
      density = res%dmat(:, :, 1)
   end subroutine converged

   subroutine show(what, x)
      character(len=*), intent(in) :: what
      real(dp), intent(in) :: x
      write (output_unit, "(a)") "  "//what//":"//to_text(x)
   end subroutine show

   function to_text(x) result(s)
      real(dp), intent(in) :: x
      character(len=12) :: s
      write (s, "(es12.3)") x
   end function to_text

end module check_esp_damping_scf_suite

program check_esp_damping_scf
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite, new_testsuite, testsuite_type
   use check_esp_damping_scf_suite, only: collect_esp_damping_scf_tests
   implicit none
   type(testsuite_type), allocatable :: testsuites(:)
   integer :: stat
   stat = 0
   testsuites = [new_testsuite("esp_damping_scf", collect_esp_damping_scf_tests)]
   call run_testsuite(testsuites(1)%collect, error_unit, stat, parallel=.false.)
   if (stat > 0) then
      write (error_unit, "(i0,a)") stat, " test(s) failed"
      error stop 1
   end if
end program check_esp_damping_scf
