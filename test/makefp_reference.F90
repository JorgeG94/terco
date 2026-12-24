module makefp_reference
   !!
   !! metalquicha's MAKEFP potential (test/pyscf_refs/makefp_*.ref, generate.py's gen_makefp) against terco's, field by
   !! field. check_makefp, check_capi_makefp and check_cli_makefp share it, so the Fortran call, the C ABI and the JSON
   !! of the command line are held to the same numbers. A `makefp_fields_t` holds the arrays flat, in the order the C ABI
   !! documents.
   !!
   !! The orbitals are matched by centroid and compared up to a sign. The reference keeps the coefficients in the order
   !! of a GAMESS file, d as xx yy zz xy xz yz and f as xxx yyy zzz xxy xxz xyy yyz xzz yzz xyz, each component
   !! normalised by itself; `compare_makefp` reorders terco's, which is all a program that writes such a file has to do.
   !!
   use pic_types, only: dp
   use pic_strings, only: to_string
   use pic_logger, only: global_logger
   use testdrive, only: error_type, check
   use trc_ao_norm, only: TRC_AO_NORM_UNIT, ao_norm_vector, ao_norm_scale_contra_row
   use trc_api, only: trc_basis_t
   use trc_cart, only: cart_ncart_of
   use trc_cart_perm, only: cart_perm_powers
   use pyscf_ref_io, only: ref_require, ref_close, ref_read_int, ref_read_real, ref_read_vector, ref_read_matrix, &
                           ref_read_matrix3
   implicit none
   private
   public :: makefp_fields_t, compare_makefp, components_to_unit, largest_difference, gamess_order

   type :: makefp_fields_t
      integer :: npoint = 0, nlmo = 0, nocc = 0, nao = 0, nfreq = 0
      real(dp) :: energy = 0.0_dp
      real(dp), allocatable :: points(:), mass(:), nuclear(:), electronic(:), dipole(:), quadrupole(:), octupole(:)
      real(dp), allocatable :: screen2(:), screen(:), centroid(:), orbitals(:), fock(:), canonical(:), energies(:)
      !! Coefficients in terco's component order, every component normalised by itself (TRC_AO_NORM_UNIT). `energies`
      !! holds the occupied ones at least.
      real(dp), allocatable :: static_pol(:), dynamic_pol(:), dipquad(:), quadquad(:)
   end type makefp_fields_t

   integer, parameter :: NF = 18
   character(len=12), parameter :: FIELD(NF) = [character(len=12) :: "energy", "points", "mass", "nuclear", "electronic", &
                                                "dipole", "quadrupole", "octupole", "screen2", "screen", "centroid", &
                                                "orbitals", "fock", "canonical", "eps", "static, dd", "dipquad", "quadquad"]

   ! What each field may differ by, absolute, in atomic units, beside the largest difference over the six references and
   ! the three interfaces on the host (gfortran 15, x86-64). The files print ten decimals, nine for octupoles and
   ! exponents, eight for coefficients, which reach 17. The rest is two SCFs converged on their own, and 4.4e-10 of a
   ! coordinate: read_xyz of the tests has an older bohr than the command line and metalquicha.
   real(dp), parameter :: TOL(NF) = [ &
                          1.0e-9_dp, &    ! energy       6e-11
                          3.0e-9_dp, &    ! points       1.7e-9, formamide's largest coordinate times 4.4e-10
                          1.0e-7_dp, &    ! mass         0
                          1.0e-12_dp, &   ! nuclear      0
                          1.0e-8_dp, &    ! electronic   1.8e-9
                          1.0e-8_dp, &    ! dipole       1.7e-9
                          1.0e-8_dp, &    ! quadrupole   1.7e-9
                          2.0e-8_dp, &    ! octupole     5.5e-9
                          2.0e-6_dp, &    ! screen2      6.5e-7, see `damping`
                          2.0e-6_dp, &    ! screen       2.1e-10
                          1.0e-8_dp, &    ! centroid     1.2e-9
                          1.0e-8_dp, &    ! orbitals     1.1e-9
                          1.0e-8_dp, &    ! fock         3.4e-10
                          1.0e-7_dp, &    ! canonical    7.0e-8
                          1.0e-8_dp, &    ! eps          4.2e-10
                          5.0e-8_dp, &    ! static, dd   5.9e-9
                          5.0e-8_dp, &    ! dipquad      6.7e-9
                          1.0e-7_dp]      ! quadquad     1.4e-8

contains

   subroutine compare_makefp(error, reference, got, sh_l, loose)
      !! `got` against test/pyscf_refs/`reference`; `sh_l` are the angular momenta of the basis's shells, in order
      type(error_type), allocatable, intent(out) :: error
      character(len=*), intent(in) :: reference
      type(makefp_fields_t), intent(in) :: got
      integer, intent(in) :: sh_l(:)
      real(dp), intent(in), optional :: loose
      !! Factor on every tolerance, for an SCF converged less tightly than the reference's (1)
      real(dp), allocatable :: rounding(:), v(:), slots(:), a(:, :), t(:, :, :), points(:, :), static(:, :, :), orbitals(:, :)
      integer, allocatable :: match(:), order(:)
      real(dp) :: worst(NF), factor
      character(len=:), allocatable :: line
      integer :: u, n, k, i, j, f
      factor = 1.0_dp
      if (present(loose)) factor = loose
      worst = 0.0_dp
      n = got%nlmo
      k = got%npoint
      associate (nao => got%nao, o => got%nocc)
         allocate (order(nao), rounding(nao))
         call gamess_order(sh_l, order, rounding)
         call ref_require(reference, u)
         call ref_read_real(u, "E_SCF", worst(1))
         worst(1) = abs(worst(1) - got%energy)
         call ref_read_int(u, "NLMO", i)
         call check(error, i == n .and. got%nfreq == 12, "number of orbitals and frequencies")
         if (allocated(error)) return
         allocate (slots(3), a(3, n), match(n), static(3, 3, n))
         call ref_read_vector(u, "SLOTS", 3, slots)
         call ref_read_matrix(u, "CENTROID", 3, n, a)
         do i = 1, n
            match(i) = minloc([(norm2(a(:, i) - got%centroid(3*j - 2:3*j)), j=1, n)], dim=1)
            worst(11) = max(worst(11), maxval(abs(a(:, i) - got%centroid(3*match(i) - 2:3*match(i)))))
         end do
         call check(error, all([(count(match == j) == 1, j=1, n)]), "every orbital has its own match")
         if (allocated(error)) return
         deallocate (a)
         allocate (a(n, n))
         call ref_read_matrix(u, "FOCK", n, n, a)
         do j = 1, n
            do i = 1, n
               ! Signs are each program's own; check_lmo_response holds what they cannot change.
               worst(13) = max(worst(13), abs(abs(a(i, j)) - abs(got%fock((match(j) - 1)*n + match(i)))))
            end do
         end do
         call ref_read_matrix3(u, "STATIC", 3, 3, n, static)
         do i = 1, n
            worst(16) = max(worst(16), maxval(abs(reshape(static(:, :, i), [9]) - &
                                                  got%static_pol(9*match(i) - 8:9*match(i)))))
         end do
         allocate (t(9, n, 12))
         call ref_read_matrix3(u, "DYNAMIC", 9, n, 12, t)
         worst(16) = max(worst(16), tensors(got%dynamic_pol, 9, [(real(i, dp), i=1, 12)]))
         deallocate (t)
         allocate (t(27, n, 3))
         call ref_read_matrix3(u, "DIPQUAD", 27, n, 3, t)
         worst(17) = tensors(got%dipquad, 27, slots)
         deallocate (t)
         allocate (t(81, n, 3))
         call ref_read_matrix3(u, "QUADQUAD", 81, n, 3, t)
         worst(18) = tensors(got%quadquad, 81, slots)

         allocate (points(3, k), v(k))
         call ref_read_matrix(u, "POINT", 3, k, points)
         worst(2) = largest_difference(reshape(points, [3*k]), got%points)
         call ref_read_vector(u, "MASS", k, v)
         worst(3) = largest_difference(v, got%mass)
         call ref_read_vector(u, "CHARGE", k, v)
         worst(4) = largest_difference(v, got%nuclear)
         call ref_read_vector(u, "ELECTRONIC", k, v)
         worst(5) = largest_difference(v, got%electronic)
         call multipole("DIPOLE", 3, got%dipole, worst(6))
         call multipole("QUADRUPOLE", 6, got%quadrupole, worst(7))
         call multipole("OCTUPOLE", 10, got%octupole, worst(8))
         call ref_read_vector(u, "SCREEN2", k, v)
         worst(9) = damping(v, got%screen2, 1)
         call ref_read_vector(u, "SCREEN", k, v)
         worst(10) = damping(v, got%screen, 2)

         allocate (orbitals(nao, n))
         call ref_read_matrix(u, "ORBITALS", nao, n, orbitals)
         do i = 1, n
            worst(12) = max(worst(12), up_to_sign(orbitals(:, i), rounding*got%orbitals((match(i) - 1)*nao + order)))
         end do
         deallocate (orbitals)
         allocate (orbitals(nao, nao))
         call ref_read_matrix(u, "CANONICAL", nao, nao, orbitals)
         do i = 1, nao
            worst(14) = max(worst(14), up_to_sign(orbitals(:, i), rounding*got%canonical((i - 1)*nao + order)))
         end do
         deallocate (v)
         allocate (v(o))
         call ref_read_vector(u, "EPS", o, v)
         worst(15) = largest_difference(v, got%energies(1:o))
         call ref_close(u)
      end associate

      line = "makefp "//reference//", largest differences:"
      do f = 1, NF
         line = line//" "//trim(FIELD(f))//to_string(worst(f), "es8.1")//merge(";", " ", f < NF)
      end do
      call global_logger%info(line)
      do f = 1, NF
         call check(error, worst(f) < factor*TOL(f), reference//", "//trim(FIELD(f))//": "//to_string(worst(f), "es10.2"))
         if (allocated(error)) return
      end do

   contains

      function tensors(mine, m, at) result(difference)
         !! `t` (m, n, size(at)) of the reference against `mine` (m, n, 12) at the frequencies `at`
         real(dp), intent(in) :: mine(:), at(:)
         integer, intent(in) :: m
         real(dp) :: difference
         integer :: p, q, first
         difference = 0.0_dp
         do q = 1, size(at)
            do p = 1, n
               first = m*((nint(at(q)) - 1)*n + match(p) - 1)
               difference = max(difference, maxval(abs(t(:, p, q) - mine(first + 1:first + m))))
            end do
         end do
      end function tensors

      subroutine multipole(tag, m, mine, difference)
         character(len=*), intent(in) :: tag
         integer, intent(in) :: m
         real(dp), intent(in) :: mine(:)
         real(dp), intent(out) :: difference
         real(dp), allocatable :: values(:, :)
         allocate (values(m, k))
         call ref_read_matrix(u, tag, m, k, values)
         difference = largest_difference(reshape(values, [m*k]), mine)
      end subroutine multipole

   end subroutine compare_makefp

   pure function damping(a, b, power) result(difference)
      !! Two sets of screening exponents through what they do, exp(-a r**power) at the smallest distance a grid point
      !! can have from a hydrogen, 0.7 van der Waals radii. The exponents themselves are not comparable: near ten the
      !! misfit is flat, and multipoles that differ in the tenth decimal move one by 2e-3 (trc_esp_damping's header).
      real(dp), intent(in) :: a(:), b(:)
      integer, intent(in) :: power
      real(dp) :: difference
      real(dp), parameter :: NEAREST = 1.4_dp
      difference = huge(1.0_dp)
      if (size(a) == size(b)) difference = maxval(abs(exp(-a*NEAREST**power) - exp(-b*NEAREST**power)))
   end function damping

   subroutine components_to_unit(bas, got)
      !! terco's own coefficients to TRC_AO_NORM_UNIT, as the C ABI does on request
      type(trc_basis_t), intent(in) :: bas
      type(makefp_fields_t), intent(inout) :: got
      real(dp), allocatable :: norm(:), c(:, :)
      allocate (norm(bas%nao))
      call ao_norm_vector(bas%nshell, bas%sh_l, bas%sh_ao, bas%nao, TRC_AO_NORM_UNIT, norm)
      c = reshape(got%orbitals, [bas%nao, got%nlmo])
      call ao_norm_scale_contra_row(norm, c)
      got%orbitals = reshape(c, [size(c)])
      c = reshape(got%canonical, [bas%nao, bas%nao])
      call ao_norm_scale_contra_row(norm, c)
      got%canonical = reshape(c, [size(c)])
   end subroutine components_to_unit

   pure function largest_difference(a, b) result(difference)
      !! Huge when the sizes differ: no comparison then passes
      real(dp), intent(in) :: a(:), b(:)
      real(dp) :: difference
      difference = huge(1.0_dp)
      if (size(a) == size(b)) difference = maxval(abs(a - b))
   end function largest_difference

   pure function up_to_sign(a, b) result(difference)
      real(dp), intent(in) :: a(:), b(:)
      real(dp) :: difference
      difference = maxval(abs(a - sign(1.0_dp, dot_product(a, b))*b))
   end function up_to_sign

   pure subroutine gamess_order(sh_l, order, rounding)
      !! `order(i)`: the terco basis function that a GAMESS file lists as its i-th; `rounding(i)`: what metalquicha's
      !! coefficient of it is short of, its constants for sqrt(4 pi/5) and sqrt(4 pi/7) having ten digits measured from
      !! a file (1.7e-8 low for d, 1.9e-9 high for f, the same in every orbital)
      integer, intent(in) :: sh_l(:)
      integer, intent(out) :: order(:)
      real(dp), intent(out) :: rounding(:)
      real(dp), parameter :: FOUR_PI = 4.0_dp*acos(-1.0_dp)
      real(dp), parameter :: SHORT(0:3) = [1.0_dp, 1.0_dp, 1.585330892_dp/sqrt(FOUR_PI/5.0_dp), &
                                           1.339849174_dp/sqrt(FOUR_PI/7.0_dp)]
      integer, parameter :: POWERS(3, 20) = reshape([ &
                                                    0, 0, 0, &
                                                    1, 0, 0, 0, 1, 0, 0, 0, 1, &
                                                    2, 0, 0, 0, 2, 0, 0, 0, 2, 1, 1, 0, 1, 0, 1, 0, 1, 1, &
                                                    3, 0, 0, 0, 3, 0, 0, 0, 3, 2, 1, 0, 2, 0, 1, 1, 2, 0, 0, 2, 1, &
                                                    1, 0, 2, 0, 1, 2, 1, 1, 1], [3, 20])
      integer, parameter :: FIRST(0:3) = [0, 1, 4, 10]
      integer :: s, i, ic, base, px, py, pz
      rounding = 1.0_dp
      base = 0
      do s = 1, size(sh_l)
         do i = 1, cart_ncart_of(sh_l(s))
            rounding(base + i) = SHORT(sh_l(s))
            do ic = 0, cart_ncart_of(sh_l(s)) - 1
               call cart_perm_powers(sh_l(s), ic, px, py, pz)
               if (all(POWERS(:, FIRST(sh_l(s)) + i) == [px, py, pz])) order(base + i) = base + ic + 1
            end do
         end do
         base = base + cart_ncart_of(sh_l(s))
      end do
   end subroutine gamess_order

end module makefp_reference
