module check_dma_scf_suite
   !!
   !! The distributed multipoles (trc_dma.F90) after terco's own SCF:
   !!
   !!  * against GAMESS's MAKEFP (RHF/6-31G*, LOCAL=BOYS), site by site: the
   !!    MONOPOLES, DIPOLES, QUADRUPOLES and OCTUPOLES sections of
   !!    metalquicha's reference potentials for water and HCN
   !!    (tools/efp_validation/reference), geometry from their COORDINATES;
   !!  * after a spherical SCF (cc-pVDZ), through sph_sph_to_cart: the sites
   !!    recomposed at one origin against the contracted moment matrices of
   !!    trc_multipoles, a separate set of kernels, and the same sites from the
   !!    file's literal general contractions as from the pruned ones;
   !!  * a spherical density handed over unconverted is refused.
   !!
   !! No product centre ties in the two GAMESS geometries (water's O-H lengths
   !! differ by 0.002 Bohr), so a broken tie rule passes here: check_dma.F90 has
   !! the ties, the f functions and the pyscf reference.
   !!
   use pic_types, only: dp
   use pic_strings, only: to_string
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use trc_basis_json, only: trc_basis_from_json, trc_basis_json_overrides
   use trc_basis_types, only: trc_basis_t, trc_pairlist_t
   use trc_dma, only: trc_dma_sites_t, trc_dma_t, trc_dma_sites, trc_dma_multipoles
   use trc_error, only: error_t
   use trc_integrals, only: trc_multipoles
   use trc_scf_driver, only: trc_scf_options_t, trc_scf_result_t, trc_scf_run
   use trc_sph, only: sph_sph_to_cart
   implicit none
   private
   public :: collect_dma_scf_tests

   integer, parameter :: N_MOMENT = 20
   real(dp), parameter :: GAMESS_TOL = 5.0e-8_dp
      !! a.u. Two SCF codes, exponents that differ in the tenth digit (metalquicha's README there) and coordinates
      !! printed to ten decimals. Measured worst 1.3e-8 (HCN, an octupole),
      !! 8.3e-9 for water.
   real(dp), parameter :: SUM_TOL = 1.0e-11_dp
      !! The sum rule at terco's own density: round-off only. Measured worst 2.1e-14.
   real(dp), parameter :: PRUNE_TOL = 1.0e-8_dp
      !! Two converged SCFs of the same space. Measured worst 2.9e-11.

   ! Per site: charge; X Y Z; XX YY ZZ XY XZ YZ; XXX YYY ZZZ XXY XXZ XYY YYZ XZZ YZZ XYZ, the electrons' part, as printed.
   real(dp), parameter :: WATER_R(3, 3) = reshape([ &
                          0.0_dp, 0.0_dp, 0.0_dp, &
                          0.0_dp, 0.0_dp, 1.8111133866_dp, &
                          1.7513980454_dp, 0.0_dp, -0.4535342371_dp], [3, 3])
   real(dp), parameter :: WATER_SITE(N_MOMENT, 5) = reshape([ &
                          -8.4260635743_dp, 0.3169691003_dp, 0.0_dp, 0.2447837977_dp, &
                          -3.9967811389_dp, -4.6491806963_dp, -3.9084064712_dp, 0.0_dp, -0.1714521237_dp, 0.0_dp, &
                          0.737393220_dp, 0.0_dp, 0.552968340_dp, 0.0_dp, 0.216820452_dp, &
                          0.254320232_dp, 0.196436392_dp, 0.259710924_dp, 0.0_dp, 0.0_dp, &
                          -0.3578129197_dp, -0.0004303061_dp, 0.0_dp, 0.0031395276_dp, &
                          -0.1785881370_dp, -0.1786161244_dp, -0.1786353502_dp, 0.0_dp, 0.0001130884_dp, 0.0_dp, &
                          -0.000177176_dp, 0.0_dp, 0.001286079_dp, 0.0_dp, 0.000455135_dp, &
                          -0.000060688_dp, 0.000463858_dp, -0.000087020_dp, 0.0_dp, 0.0_dp, &
                          -0.3576657398_dp, 0.0029245913_dp, 0.0_dp, -0.0012022524_dp, &
                          -0.1782553605_dp, -0.1782965808_dp, -0.1783261459_dp, 0.0_dp, 0.0001096664_dp, 0.0_dp, &
                          0.001181645_dp, 0.0_dp, -0.000516827_dp, 0.0_dp, -0.000174140_dp, &
                          0.000432668_dp, -0.000174776_dp, 0.000432407_dp, 0.0_dp, 0.0_dp, &
                          -0.4224278524_dp, -0.0179871948_dp, 0.0_dp, -0.3593844720_dp, &
                          -0.1634341080_dp, -0.1754434567_dp, -0.1847248106_dp, 0.0_dp, -0.0000985319_dp, 0.0_dp, &
                          -0.030029193_dp, 0.0_dp, -0.916304263_dp, 0.0_dp, -0.282389409_dp, &
                          -0.013160309_dp, -0.280623317_dp, -0.013319804_dp, 0.0_dp, 0.0_dp, &
                          -0.4360299137_dp, -0.3524167407_dp, 0.0_dp, 0.0607076807_dp, &
                          -0.2003395033_dp, -0.1922155175_dp, -0.1924262543_dp, 0.0_dp, 0.0050897342_dp, 0.0_dp, &
                          -0.891977011_dp, 0.0_dp, 0.127690924_dp, 0.0_dp, 0.059317430_dp, &
                          -0.274767871_dp, 0.042208527_dp, -0.278385368_dp, 0.0_dp, 0.0_dp], [N_MOMENT, 5])
   real(dp), parameter :: HCN_R(3, 3) = reshape([ &
                          0.0_dp, 0.0_dp, 0.0_dp, &
                          0.0_dp, 0.0_dp, 2.1845232418_dp, &
                          0.0_dp, 0.0_dp, 4.2008608707_dp], [3, 3])
   real(dp), parameter :: HCN_SITE(N_MOMENT, 5) = reshape([ &
                          -6.7547799697_dp, 0.0_dp, 0.0_dp, 0.5752432388_dp, &
                          -3.7033068510_dp, -3.7033068510_dp, -3.8742314409_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
                          0.0_dp, 0.0_dp, 1.626065530_dp, 0.0_dp, 0.500607427_dp, &
                          0.0_dp, 0.500607427_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
                          -4.7557634447_dp, 0.0_dp, 0.0_dp, -0.5155244763_dp, &
                          -2.7002222795_dp, -2.7002222795_dp, -2.7362234167_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
                          0.0_dp, 0.0_dp, -1.680784740_dp, 0.0_dp, -0.482985154_dp, &
                          0.0_dp, -0.482985154_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
                          -0.6003915832_dp, 0.0_dp, 0.0_dp, 0.0545603774_dp, &
                          -0.3282264680_dp, -0.3282264680_dp, -0.3347903729_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
                          0.0_dp, 0.0_dp, 0.083701122_dp, 0.0_dp, 0.029138324_dp, &
                          0.0_dp, 0.029138324_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
                          -1.5360615118_dp, 0.0_dp, 0.0_dp, -0.2919924104_dp, &
                          -1.6876638542_dp, -1.6876638542_dp, -0.9204384831_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
                          0.0_dp, 0.0_dp, -0.694468422_dp, 0.0_dp, -0.275515999_dp, &
                          0.0_dp, -0.275515999_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
                          -0.3530034906_dp, 0.0_dp, 0.0_dp, -0.1408751360_dp, &
                          -0.2566440180_dp, -0.2566440180_dp, -0.2632258727_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
                          0.0_dp, 0.0_dp, -0.381790752_dp, 0.0_dp, -0.126082849_dp, &
                          0.0_dp, -0.126082849_dp, 0.0_dp, 0.0_dp, 0.0_dp], [N_MOMENT, 5])

contains

   subroutine collect_dma_scf_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("water RHF/6-31G* matches GAMESS's MAKEFP", test_gamess_water), &
                  new_unittest("HCN RHF/6-31G* matches GAMESS's MAKEFP", test_gamess_hcn), &
                  new_unittest("a spherical SCF obeys the sum rule", test_spherical) &
                  ]
   end subroutine collect_dma_scf_tests

   subroutine test_gamess_water(error)
      type(error_type), allocatable, intent(out) :: error
      call compare_gamess("water", [8, 1, 1], WATER_R, WATER_SITE, error)
   end subroutine test_gamess_water

   subroutine test_gamess_hcn(error)
      type(error_type), allocatable, intent(out) :: error
      call compare_gamess("HCN", [7, 6, 1], HCN_R, HCN_SITE, error)
   end subroutine test_gamess_hcn

   subroutine compare_gamess(name, z, r, reference, error)
      character(len=*), intent(in) :: name
      integer, intent(in) :: z(:)
      real(dp), intent(in) :: r(:, :), reference(:, :)
      type(error_type), allocatable, intent(out) :: error
      type(trc_basis_t) :: b
      type(trc_dma_sites_t) :: sites
      real(dp), allocatable :: density(:, :), moments(:, :)
      real(dp) :: worst
      integer :: at(2)

      call converged(z, r, "6-31gs", .true., b, density, error)
      if (allocated(error)) return
      call multipoles(b, density, sites, moments, error)
      if (allocated(error)) return
      call check(error, size(moments, 2), size(reference, 2), name//": number of expansion points")
      if (allocated(error)) return
      worst = maxval(abs(moments - reference))
      at = maxloc(abs(moments - reference))
      call show(name//" against GAMESS", worst)
      call check(error, worst < GAMESS_TOL, name//": component "//to_string(at(1))//" at point "//to_string(at(2))// &
                 " differs from GAMESS by "//to_text(worst))
      call b%release()
   end subroutine compare_gamess

   subroutine test_spherical(error)
      type(error_type), allocatable, intent(out) :: error
      type(trc_basis_t) :: b, b_literal
      type(trc_pairlist_t) :: pairs
      type(trc_dma_sites_t) :: sites
      type(trc_dma_t) :: m
      type(error_t) :: err
      real(dp), allocatable :: density(:, :), literal(:, :), a(:, :), a_literal(:, :), mmat(:, :, :), d_sph(:, :)
      real(dp), parameter :: ORIGIN(3) = [0.3_dp, -0.2_dp, 0.5_dp]
      ! X, Y, Z among trc_multipoles's 39 matrices: 3 dipole, then the full quadrupole and octupole, last index fastest
      integer, parameter :: AT_MATRIX(2:N_MOMENT) = [1, 2, 3, 4, 8, 12, 5, 6, 9, &
                                                     13, 26, 39, 14, 15, 17, 27, 21, 30, 18]
      real(dp) :: total(N_MOMENT), direct(N_MOMENT), worst
      integer :: k

      call converged([8, 1, 1], WATER_R, "cc-pvdz", .true., b, density, error)
      if (allocated(error)) return
      call check(error, b%spherical .and. b%nao_sph < b%nao, "cc-pVDZ did not run spherical")
      if (allocated(error)) return
      call multipoles(b, density, sites, a, error)
      if (allocated(error)) return

      call pairs%build(b, 0.0_dp)
      call pairs%to_device()
      allocate (mmat(b%nao, b%nao, 39))
      !$acc enter data create(mmat)
      call trc_multipoles(b, pairs, ORIGIN, mmat)
      !$acc update self(mmat)
      !$acc exit data delete(mmat)
      direct(1) = -10.0_dp
      do k = 2, N_MOMENT
         direct(k) = -sum(density*mmat(:, :, AT_MATRIX(k)))
      end do
      total = recomposed(sites%points, a, ORIGIN)
      worst = maxval(abs(total - direct))
      call show("spherical water sum rule", worst)
      call check(error, worst < SUM_TOL, "the recomposed moments differ from trc_multipoles by "//to_text(worst))
      call pairs%release()
      if (allocated(error)) return

      allocate (d_sph(b%nao_sph, b%nao_sph), source=0.0_dp)
      call trc_dma_multipoles(b, d_sph, sites, m, err)
      call check(error, err%has_error(), "an unconverted spherical density was accepted")
      if (allocated(error)) return

      call converged([8, 1, 1], WATER_R, "cc-pvdz", .false., b_literal, literal, error)
      if (allocated(error)) return
      call check(error, sum(b_literal%sh_np) > sum(b%sh_np), "pruning removed no primitive: this compares nothing")
      if (allocated(error)) return
      call multipoles(b_literal, literal, sites, a_literal, error)
      if (allocated(error)) return
      worst = maxval(abs(a - a_literal))
      call show("literal against pruned contractions", worst)
      call check(error, worst < PRUNE_TOL, "the form of the contraction moved a multipole by "//to_text(worst))
      call b%release()
      call b_literal%release()
   end subroutine test_spherical

   subroutine converged(z, r, basis, prune, b, density, error)
      !! The RHF density in the Cartesian AO space, `b` left on the device
      integer, intent(in) :: z(:)
      real(dp), intent(in) :: r(:, :)
      character(len=*), intent(in) :: basis
      logical, intent(in) :: prune
      type(trc_basis_t), intent(out) :: b
      real(dp), allocatable, intent(out) :: density(:, :)
      type(error_type), allocatable, intent(out) :: error
      type(trc_scf_options_t) :: opts
      type(trc_scf_result_t) :: res
      type(error_t) :: err

      call trc_basis_from_json("basis_sets/"//basis//".json", size(z), z, r, b, err, &
                               overrides=trc_basis_json_overrides(prune=prune))
      call check(error,.not. err%has_error(), "basis: "//err%get_message())
      if (allocated(error)) return
      call b%to_device()
      opts%conv_energy = 1.0e-12_dp
      opts%conv_diis = 1.0e-10_dp
      opts%max_iteration = 200
      call trc_scf_run(b, sum(z)/2, sum(z)/2, opts, res)
      call check(error, res%converged, "the SCF did not converge")
      if (allocated(error)) return
      allocate (density(b%nao, b%nao))
      if (b%spherical) then
         call sph_sph_to_cart(b, res%dmat(:, :, 1), density)
      else
         density = res%dmat(:, :, 1)
      end if
   end subroutine converged

   subroutine multipoles(b, density, sites, a, error)
      !! The module's four blocks as one (20, n) array
      type(trc_basis_t), intent(in) :: b
      real(dp), intent(in) :: density(:, :)
      type(trc_dma_sites_t), intent(out) :: sites
      real(dp), allocatable, intent(out) :: a(:, :)
      type(error_type), allocatable, intent(out) :: error
      type(trc_dma_t) :: m
      type(error_t) :: err
      call trc_dma_sites(b, sites, err)
      call trc_dma_multipoles(b, density, sites, m, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      allocate (a(N_MOMENT, size(m%electronic)))
      a(1, :) = m%electronic
      a(2:4, :) = m%dipole
      a(5:10, :) = m%quadrupole
      a(11:20, :) = m%octupole
   end subroutine multipoles

   pure function recomposed(points, a, origin) result(v)
      !! Every point's moments moved to `origin` and added
      real(dp), intent(in) :: points(:, :), a(:, :), origin(3)
      real(dp) :: v(N_MOMENT)
      integer, parameter :: P(3, 11:N_MOMENT) = reshape([1, 1, 1, 2, 2, 2, 3, 3, 3, 1, 1, 2, 1, 1, 3, 1, 2, 2, 2, 2, 3, &
                                                         1, 3, 3, 2, 3, 3, 1, 2, 3], [3, 10])
      integer, parameter :: S(2, 5:10) = reshape([1, 1, 2, 2, 3, 3, 1, 2, 1, 3, 2, 3], [2, 6])
      integer, parameter :: S_AT(3, 3) = reshape([5, 8, 9, 8, 6, 10, 9, 10, 7], [3, 3])
      real(dp) :: r(3)
      integer :: n, c, i, j, k
      v = 0.0_dp
      do n = 1, size(a, 2)
         r = points(:, n) - origin
         v(1) = v(1) + a(1, n)
         v(2:4) = v(2:4) + a(2:4, n) + a(1, n)*r
         do c = 5, 10
            i = S(1, c)
            j = S(2, c)
            v(c) = v(c) + a(c, n) + a(1 + i, n)*r(j) + a(1 + j, n)*r(i) + a(1, n)*r(i)*r(j)
         end do
         do c = 11, N_MOMENT
            i = P(1, c)
            j = P(2, c)
            k = P(3, c)
            v(c) = v(c) + a(c, n) + a(S_AT(i, j), n)*r(k) + a(S_AT(i, k), n)*r(j) + a(S_AT(j, k), n)*r(i) &
                   + a(1 + i, n)*r(j)*r(k) + a(1 + j, n)*r(i)*r(k) + a(1 + k, n)*r(i)*r(j) + a(1, n)*r(i)*r(j)*r(k)
         end do
      end do
   end function recomposed

   subroutine show(what, x)
      use, intrinsic :: iso_fortran_env, only: output_unit
      character(len=*), intent(in) :: what
      real(dp), intent(in) :: x
      write (output_unit, "(a)") "  "//what//": worst difference"//to_text(x)
   end subroutine show

   function to_text(x) result(s)
      real(dp), intent(in) :: x
      character(len=12) :: s
      write (s, "(es12.3)") x
   end function to_text

end module check_dma_scf_suite

program check_dma_scf
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite, new_testsuite, testsuite_type
   use check_dma_scf_suite, only: collect_dma_scf_tests
   implicit none
   type(testsuite_type), allocatable :: testsuites(:)
   integer :: stat
   stat = 0
   testsuites = [new_testsuite("dma_scf", collect_dma_scf_tests)]
   call run_testsuite(testsuites(1)%collect, error_unit, stat, parallel=.false.)
   if (stat > 0) then
      write (error_unit, "(i0,a)") stat, " test(s) failed"
      error stop 1
   end if
end program check_dma_scf
