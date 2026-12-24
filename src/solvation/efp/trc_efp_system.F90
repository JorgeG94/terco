!
! Many placed fragments as flat device arrays.
!
! The placement (the frame of three atoms, the rotation of each tensor and of the orbitals) is metalquicha's
! (mqc_czt_efp_rotate, MIT). There a rotated copy of the whole potential is made for each fragment on the host; here the
! potentials are mapped once and one launch each places the points, the orbitals' tensors and the orbital coefficients.
#include "inc/trc_dc_index.inc"

module trc_efp_system
   !! A set of fragments ready for the interaction energy: a few unique potentials, and for each fragment which one it is and
   !! the rotation and shift that carry the potential's own atoms onto the fragment's.
   !!
   !! Everything an energy kernel reads is here, in the laboratory frame, on the device from `trc_efp_system_build` until
   !! `release`. Quantities that a rotation leaves alone (exponents, Fock matrices, orbital energies) are kept per potential.
   !!
   !! **Memory.** For each fragment 8 (28 points + 472 orbitals + nao (localised + canonical orbitals)) bytes, 74 kB for a
   !! water with 83 functions, of which 58 kB are the orbital coefficients.
   use pic_types, only: dp, default_int, int64
   use pic_lapack_interfaces, only: pic_syev
   use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
   use pic_strings, only: to_string
   use pic_format, only: to_string_fixed
   use trc_cart, only: cart_ncart_of
   use trc_cart_perm, only: cart_perm_powers
   use trc_casimir, only: CASIMIR_N
   use trc_device_memory, only: device_memory_fits
   use trc_efp_potential, only: trc_efp_potential_t, EFP_LMAX, EFP_MAX_CART, N_DIPQUAD, N_QUADQUAD
   use trc_error, only: error_t, ERROR_VALIDATION
   implicit none
   private

   public :: trc_efp_system_t
   public :: trc_efp_system_build
   public :: efp_system_superpose
   public :: efp_system_assign

   ! One expansion point: position, monopole and its two parts, screening exponent, dipole, quadrupole, octupole (the
   ! potential's component order), and the valence charge of the nucleus there.
   integer, parameter, public :: PT_X = 1, PT_Q = 4, PT_QE = 5, PT_QN = 6, PT_ALPHA = 7, PT_D = 8, PT_QUAD = 11, &
                                 PT_OCT = 17, PT_VALENCE = 27, N_PT = 27
   ! One localised orbital: the centroid of its static polarisability and that tensor, then the centroid of the dynamic ones.
   integer, parameter, public :: OP_X = 1, OP_POL = 4, OP_CENTRE = 13, N_OP = 15
   ! The dynamic tensors of one orbital at one frequency: isotropic dipole and quadrupole polarisabilities, the dipole one,
   ! (dipole, field) with the dipole fastest, and the dipole-quadrupole one, dipole slowest.
   integer, parameter, public :: DY_ISO = 1, DY_ISO_QQ = 2, DY_POL = 3, DY_DQ = 12, N_DY = 38
   ! One fragment: its potential, and where its rows start (zero based) and how many there are.
   integer, parameter, public :: FR_TYPE = 1, FR_POINT = 2, FR_NPOINT = 3, FR_LMO = 4, FR_NLMO = 5, FR_SHELL = 6, &
                                 FR_NSHELL = 7, FR_NAO = 8, FR_NOCC = 9, FR_NMO = 10, FR_CENTRE = 11, N_FR = 11
   ! One shell of a potential: l, primitives, first function and centre row (both zero based).
   integer, parameter, public :: SH_L = 1, SH_NP = 2, SH_AO = 3, SH_CENTRE = 4, N_SH = 4
   ! What bounds a shell's part of an overlap: smallest exponent, sum of |coefficients|, and the largest coefficient of an
   ! occupied and of any orbital on it.
   integer, parameter, public :: BD_EXP = 1, BD_SUM = 2, BD_OCC = 3, BD_ALL = 4, N_BD = 4
   ! One potential: rows of the per-potential arrays, zero based.
   integer, parameter, public :: TY_FOCK = 1, TY_ENERGY = 2, N_TY = 2

   integer, parameter :: N_MOTION = 12
      !! A rotation, by columns, and a shift
   real(dp), parameter :: PLACEMENT_TOLERANCE = 1.0e-3_dp
      !! Bohr, root mean square. A fragment is rigid: a larger misfit is another geometry, or atoms in another order.

   real(dp), parameter :: FIT_TOLERANCE = 0.5_dp
      !! The same for a best fit. Thermal distortions of a small molecule are a few tenths; another conformer is more.

   type :: trc_efp_system_t
      integer :: n_fragments = 0, n_types = 0
      integer :: n_points = 0
      integer :: n_lmo = 0
      integer :: n_shells = 0
         !! Shells of all potentials (not of all fragments)
      integer :: n_centres = 0
         !! Atoms of all fragments
      integer :: max_prim = 0
      logical :: has_screen = .false., has_static = .false., has_dispersion = .false., has_dipquad = .false., &
                 has_quadquad = .false., has_overlap = .false., has_transfer = .false.
         !! True where every fragment has the data
      real(dp) :: worst_misfit = 0.0_dp
         !! Largest rms distance of a fragment's atoms from its potential's, Bohr
      real(dp) :: mean_misfit = 0.0_dp
      logical :: mapped = .false.
      integer, allocatable :: fragment(:, :)
         !! (N_FR, n_fragments)
      integer, allocatable :: type_row(:, :)
         !! (N_TY, n_types)
      integer(int64), allocatable :: orbital_at(:, :)
         !! (2, n_fragments) elements of `orbitals` before a fragment's localised and its canonical ones
      real(dp), allocatable :: points(:, :)
         !! (N_PT, n_points)
      integer, allocatable :: point_owner(:), lmo_owner(:)
      real(dp), allocatable :: lmo(:, :)
         !! (N_OP, n_lmo)
      real(dp), allocatable :: dynamic(:, :, :)
         !! (N_DY, CASIMIR_N, n_lmo)
      real(dp), allocatable :: orbitals(:)
         !! Each fragment's (nao, n_lmo) and (nao, n_mo) coefficients
      real(dp), allocatable :: centre(:, :)
         !! (3, n_centres) nuclei
      integer, allocatable :: shell(:, :)
         !! (N_SH, n_shells)
      real(dp), allocatable :: shell_e(:, :), shell_c(:, :), shell_bound(:, :)
         !! (max_prim | max_prim | N_BD, n_shells)
      real(dp), allocatable :: fock(:), energy(:)
         !! Per potential, at `type_row`: Fock matrix of the localised orbitals, occupied orbital energies
   contains
      procedure :: release => efp_system_release
   end type trc_efp_system_t

   type :: packed_t
      !! The potentials in their own frames, laid out as the placed arrays are
      real(dp), allocatable :: points(:, :), lmo(:, :), dynamic(:, :, :), orbitals(:)
      integer, allocatable :: point_at(:), lmo_at(:)
      integer(int64), allocatable :: orbital_at(:)
   end type packed_t

contains

   subroutine efp_system_release(this)
      class(trc_efp_system_t), intent(inout) :: this
      ! A placement that was refused has some of the arrays only, and none on the device: they go with the variable.
      if (.not. this%mapped) return
      !$acc exit data delete(this%fragment, this%type_row, this%orbital_at, this%points, this%point_owner)
      !$acc exit data delete(this%lmo_owner, this%lmo, this%dynamic, this%orbitals, this%centre)
      !$acc exit data delete(this%shell, this%shell_e, this%shell_c, this%shell_bound, this%fock, this%energy)
      this%mapped = .false.
      deallocate (this%fragment, this%type_row, this%orbital_at, this%points, this%point_owner, this%lmo_owner, this%lmo, &
                  this%dynamic, this%orbitals, this%centre, this%shell, this%shell_e, this%shell_c, this%shell_bound, &
                  this%fock, this%energy)
      this%n_fragments = 0
   end subroutine efp_system_release

   subroutine efp_system_superpose(own, placed, best_fit, rotation, shift, misfit, error)
      !! The rigid motion placed = rotation own + shift and the rms distance it leaves
      !!
      !! With `best_fit` the motion of least rms distance, every atom counting the same. Without, the motion that takes the
      !! frame of three atoms over: a rigid fragment fixes it, and the misfit tests the rigidity. The three are the
      !! first atom, the one farthest from it, and the one farthest from the line through those two.
      real(dp), intent(in) :: own(:, :), placed(:, :)
         !! (3, atoms), Bohr
      logical, intent(in) :: best_fit
      real(dp), intent(out) :: misfit
      real(dp), intent(out) :: rotation(3, 3), shift(3)
      type(error_t), intent(inout) :: error
      real(dp), parameter :: COLLINEAR = 1.0e-3_dp
         !! Bohr: an atom this close to the line fixes no orientation
      real(dp) :: far, d
      real(dp) :: frame_own(3, 3), frame_placed(3, 3), axis(3)
      integer :: n, k, second, third

      n = size(own, 2)
      rotation = reshape([1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp], [3, 3])
      shift = placed(:, 1) - own(:, 1)
      misfit = 0.0_dp
      if (n == 1) return

      second = 1
      far = 0.0_dp
      do k = 2, n
         d = norm2(own(:, k) - own(:, 1))
         if (d > far) then
            far = d
            second = k
         end if
      end do
      axis = own(:, second) - own(:, 1)
      if (far > 0.0_dp) axis = axis/far
      third = 1
      far = 0.0_dp
      do k = 2, n
         d = norm2(own(:, k) - own(:, 1) - dot_product(own(:, k) - own(:, 1), axis)*axis)
         if (d > far) then
            far = d
            third = k
         end if
      end do
      if (far < COLLINEAR) then
         call error%set(ERROR_VALIDATION, "fragment placement: a linear fragment has no orientation about its axis, and "// &
                        "its orbitals and polarizabilities depend on one")
         return
      end if
      if (best_fit) then
         rotation = least_squares_rotation(own, placed)
      else
         frame_own = frame(own(:, 1), own(:, second), own(:, third))
         frame_placed = frame(placed(:, 1), placed(:, second), placed(:, third))
         rotation = matmul(frame_placed, transpose(frame_own))
      end if
      shift = sum(placed, dim=2)/real(n, dp) - matmul(rotation, sum(own, dim=2)/real(n, dp))
      do k = 1, n
         misfit = misfit + sum((matmul(rotation, own(:, k)) + shift - placed(:, k))**2)
      end do
      misfit = sqrt(misfit/real(n, dp))
   end subroutine efp_system_superpose

   function least_squares_rotation(own, placed) result(rotation)
      !! Horn, J. Opt. Soc. Am. A 4, 629 (1987): the quaternion is the eigenvector of the largest eigenvalue of a 4 x 4
      !! matrix made of the correlation of the two centred sets. Always a proper rotation, for a planar fragment too, and
      !! never a mirror image. A failed diagonalisation gives NaN, which the misfit test refuses.
      real(dp), intent(in) :: own(:, :), placed(:, :)
      real(dp) :: rotation(3, 3)
      integer, parameter :: N_QUATERNION = 4
      real(dp) :: q0, q1, q2, q3
      real(dp) :: s(3, 3), a(3), b(3), m(N_QUATERNION, N_QUATERNION), level(N_QUATERNION)
      integer(default_int) :: info
      integer :: k, j

      a = sum(own, dim=2)/real(size(own, 2), dp)
      b = sum(placed, dim=2)/real(size(own, 2), dp)
      s = 0.0_dp
      do k = 1, size(own, 2)
         do j = 1, 3
            s(:, j) = s(:, j) + (own(:, k) - a)*(placed(j, k) - b(j))
         end do
      end do
      m(:, 1) = [s(1, 1) + s(2, 2) + s(3, 3), s(2, 3) - s(3, 2), s(3, 1) - s(1, 3), s(1, 2) - s(2, 1)]
      m(:, 2) = [m(2, 1), s(1, 1) - s(2, 2) - s(3, 3), s(1, 2) + s(2, 1), s(3, 1) + s(1, 3)]
      m(:, 3) = [m(3, 1), m(3, 2), s(2, 2) - s(1, 1) - s(3, 3), s(2, 3) + s(3, 2)]
      m(:, 4) = [m(4, 1), m(4, 2), m(4, 3), s(3, 3) - s(1, 1) - s(2, 2)]
      call pic_syev(m, level, jobz="V", uplo="U", info=info)
      if (info /= 0) m = ieee_value(1.0_dp, ieee_quiet_nan)
      q0 = m(1, N_QUATERNION)
      q1 = m(2, N_QUATERNION)
      q2 = m(3, N_QUATERNION)
      q3 = m(4, N_QUATERNION)
      rotation(:, 1) = [q0*q0 + q1*q1 - q2*q2 - q3*q3, 2.0_dp*(q1*q2 + q0*q3), 2.0_dp*(q1*q3 - q0*q2)]
      rotation(:, 2) = [2.0_dp*(q1*q2 - q0*q3), q0*q0 - q1*q1 + q2*q2 - q3*q3, 2.0_dp*(q2*q3 + q0*q1)]
      rotation(:, 3) = [2.0_dp*(q1*q3 + q0*q2), 2.0_dp*(q2*q3 - q0*q1), q0*q0 - q1*q1 - q2*q2 + q3*q3]
   end function least_squares_rotation

   pure function misfit_hint(fit) result(text)
      logical, intent(in) :: fit
      character(len=:), allocatable :: text
      if (fit) then
         text = "another conformer or a mirror image needs its own potential, and the atoms must be in the potential's order"
      else
         text = "a fragment is rigid, and its atoms must be in the potential's order; --efp-fit (best_fit) accepts distorted ones"
      end if
   end function misfit_hint

   pure function frame(a, b, c) result(t)
      !! Right-handed: along b - a, then c - a without that part, then their product. Coincident points give zeros or NaN,
      !! which the misfit test refuses.
      real(dp), intent(in) :: a(3), b(3), c(3)
      real(dp) :: t(3, 3)
      t(:, 1) = (b - a)/norm2(b - a)
      t(:, 2) = c - a - dot_product(c - a, t(:, 1))*t(:, 1)
      t(:, 2) = t(:, 2)/norm2(t(:, 2))
      t(1, 3) = t(2, 1)*t(3, 2) - t(3, 1)*t(2, 2)
      t(2, 3) = t(3, 1)*t(1, 2) - t(1, 1)*t(3, 2)
      t(3, 3) = t(1, 1)*t(2, 2) - t(2, 1)*t(1, 2)
   end function frame

   subroutine trc_efp_system_build(potentials, type_of, coordinates, system, error, best_fit)
      !! Place the fragments. Fragment f is `potentials(type_of(f))`, and `coordinates` has the atoms of all fragments, one
      !! after another, each in its potential's order. The nuclei
      !! of the system are the potentials' own, moved, not `coordinates`.
      type(trc_efp_potential_t), intent(in) :: potentials(:)
      integer, intent(in) :: type_of(:)
      real(dp), intent(in) :: coordinates(:, :)
         !! (3, atoms of all fragments), Bohr
      type(trc_efp_system_t), intent(out) :: system
      type(error_t), intent(inout) :: error
      logical, intent(in), optional :: best_fit
         !! See `efp_system_superpose`; false by default

      type(packed_t) :: packed
      real(dp), allocatable :: motion(:, :), turn(:, :, :, :)
      real(dp) :: misfit, tolerance
      real(dp) :: rotation(3, 3), shift(3)
      integer(int64) :: n_orbital, bytes
      integer :: f, t, at, k
      logical :: fit

      if (error%has_error()) return
      call check_input(potentials, type_of, coordinates, error)
      if (error%has_error()) return
      fit = .false.
      if (present(best_fit)) fit = best_fit
      tolerance = merge(FIT_TOLERANCE, PLACEMENT_TOLERANCE, fit)
      system%n_fragments = size(type_of)
      system%n_types = size(potentials)
      call pack_potentials(potentials, packed, system)

      allocate (system%fragment(N_FR, system%n_fragments), system%orbital_at(2, system%n_fragments))
      allocate (motion(N_MOTION, system%n_fragments), turn(EFP_MAX_CART, EFP_MAX_CART, 0:EFP_LMAX, system%n_fragments))
      allocate (system%centre(3, size(coordinates, 2)))
      at = 0
      n_orbital = 0
      do f = 1, system%n_fragments
         t = type_of(f)
         associate (p => potentials(t), row => system%fragment(:, f))
            call efp_system_superpose(p%points(:, :p%n_atoms), coordinates(:, at + 1:at + p%n_atoms), fit, rotation, &
                                      shift, misfit, error)
            if (error%has_error()) return
            ! True for a NaN as well
            if (.not. misfit <= tolerance) then
               call error%set(ERROR_VALIDATION, "fragment placement: fragment "//to_string(f)//" is "// &
                              to_string_fixed(misfit, 5)//" Bohr rms from the geometry of potential '"//p%name// &
                              "' (at most "//to_string_fixed(tolerance, 5)//"): "//misfit_hint(fit))
               return
            end if
            system%worst_misfit = max(system%worst_misfit, misfit)
            system%mean_misfit = system%mean_misfit + misfit/real(system%n_fragments, dp)
            do k = 1, p%n_atoms
               system%centre(:, at + k) = matmul(rotation, p%points(:, k)) + shift
            end do
            motion(:, f) = [rotation, shift]
            call cartesian_turns(rotation, turn(:, :, :, f))
            row(FR_TYPE) = t
            row(FR_CENTRE) = at
            row(FR_POINT) = system%n_points
            row(FR_NPOINT) = p%n_points
            row(FR_LMO) = system%n_lmo
            row(FR_NLMO) = p%n_lmo
            row(FR_SHELL) = packed_shells_before(potentials, t)
            row(FR_NSHELL) = p%n_shells
            row(FR_NAO) = p%nao
            row(FR_NOCC) = p%n_occ
            row(FR_NMO) = p%n_mo
            system%orbital_at(:, f) = [n_orbital, n_orbital + int(p%nao, int64)*p%n_lmo]
            n_orbital = n_orbital + int(p%nao, int64)*(p%n_lmo + p%n_mo)
            system%n_points = system%n_points + p%n_points
            system%n_lmo = system%n_lmo + p%n_lmo
            at = at + p%n_atoms
         end associate
      end do
      system%n_centres = at

      bytes = 8_int64*(int(N_PT + 1, int64)*system%n_points + int(N_OP + N_DY*CASIMIR_N + 1, int64)*system%n_lmo + n_orbital)
      if (.not. device_memory_fits(error, "fragment interaction: placing "//to_string(system%n_fragments)//" fragments", &
                                   bytes, hint="use fewer fragments or smaller projection bases")) return
      allocate (system%points(N_PT, system%n_points), system%point_owner(system%n_points))
      allocate (system%lmo(N_OP, system%n_lmo), system%lmo_owner(system%n_lmo))
      allocate (system%dynamic(N_DY, CASIMIR_N, system%n_lmo), system%orbitals(max(1_int64, n_orbital)))
      call place(system, packed, motion, turn)
   end subroutine trc_efp_system_build

   subroutine efp_system_assign(potentials, element, coordinates, type_of, error, best_fit)
      !! Cut a list of atoms into fragments. The next fragment is the potential whose elements the next atoms have, in its
      !! order; of several, the one with the most atoms, and among those the one whose geometry fits best.
      type(trc_efp_potential_t), intent(in) :: potentials(:)
      integer, intent(in) :: element(:)
      real(dp), intent(in) :: coordinates(:, :)
         !! (3, atoms), Bohr
      integer, allocatable, intent(out) :: type_of(:)
      type(error_t), intent(inout) :: error
      logical, intent(in), optional :: best_fit
         !! See `efp_system_superpose`; false by default
      real(dp) :: misfit, best_misfit
      real(dp) :: rotation(3, 3), shift(3)
      integer, allocatable :: found(:)
      integer :: at, t, n, best, best_n, n_fragments
      logical :: fit

      fit = .false.
      if (present(best_fit)) fit = best_fit
      allocate (type_of(size(element)))
      n_fragments = 0
      at = 0
      do while (at < size(element))
         best = 0
         best_n = 0
         best_misfit = huge(1.0_dp)
         do t = 1, size(potentials)
            n = potentials(t)%n_atoms
            if (n < max(1, best_n) .or. at + n > size(element)) cycle
            if (any(element(at + 1:at + n) /= potentials(t)%element)) cycle
            call efp_system_superpose(potentials(t)%points(:, :n), coordinates(:, at + 1:at + n), fit, rotation, shift, &
                                      misfit, error)
            if (error%has_error()) return
            if (n == best_n .and. .not. misfit < best_misfit) cycle
            best = t
            best_n = n
            best_misfit = misfit
         end do
         if (best == 0) then
            call error%set(ERROR_VALIDATION, "fragment placement: no potential has the elements of the atoms from number "// &
                           to_string(at + 1)//" on; a fragment's atoms must follow each other in its potential's order")
            return
         end if
         n_fragments = n_fragments + 1
         type_of(n_fragments) = best
         at = at + best_n
      end do
      ! Through a second array: nvfortran 26.9 gets some forms of `a = a(section)` wrong.
      found = type_of(:n_fragments)
      call move_alloc(found, type_of)
   end subroutine efp_system_assign

   subroutine check_input(potentials, type_of, coordinates, error)
      type(trc_efp_potential_t), intent(in) :: potentials(:)
      integer, intent(in) :: type_of(:)
      real(dp), intent(in) :: coordinates(:, :)
      type(error_t), intent(inout) :: error
      integer :: f, atoms

      if (size(type_of) < 1) then
         call error%set(ERROR_VALIDATION, "fragment interaction: no fragments")
         return
      end if
      if (any(type_of < 1) .or. any(type_of > size(potentials))) then
         call error%set(ERROR_VALIDATION, "fragment interaction: a fragment names a potential that is not there")
         return
      end if
      do f = 1, size(potentials)
         if (potentials(f)%n_atoms < 1) then
            call error%set(ERROR_VALIDATION, "fragment interaction: potential "//to_string(f)//" is empty")
            return
         end if
         if (potentials(f)%n_shells == 0) cycle
         if (maxval(potentials(f)%sh_l) > EFP_LMAX) then
            call error%set(ERROR_VALIDATION, "fragment interaction: potential '"//potentials(f)%name//"' has a shell above f")
            return
         end if
      end do
      atoms = 0
      do f = 1, size(type_of)
         atoms = atoms + potentials(type_of(f))%n_atoms
      end do
      if (size(coordinates, 1) /= 3 .or. size(coordinates, 2) /= atoms) then
         call error%set(ERROR_VALIDATION, "fragment interaction: the fragments have "//to_string(atoms)// &
                        " atoms, and "//to_string(size(coordinates, 2))//" positions are given")
      end if
   end subroutine check_input

   pure function packed_shells_before(potentials, t) result(n)
      type(trc_efp_potential_t), intent(in) :: potentials(:)
      integer, intent(in) :: t
      integer :: n
      n = sum(potentials(:t - 1)%n_shells)
   end function packed_shells_before

   subroutine pack_potentials(potentials, packed, system)
      !! The potentials' own rows, and the part of the system that no placement changes
      type(trc_efp_potential_t), intent(in) :: potentials(:)
      type(packed_t), intent(out) :: packed
      type(trc_efp_system_t), intent(inout) :: system
      integer(int64) :: n_orbital
      integer :: t, k, n_fock, n_energy, s, next

      system%n_shells = sum(potentials%n_shells)
      system%has_screen = all(potentials%has_screen)
      system%has_static = all(potentials%has_static)
      system%has_dispersion = all(potentials%has_dynamic)
      system%has_dipquad = all(potentials%has_dipquad)
      system%has_quadquad = all(potentials%has_quadquad)
      system%has_overlap = all(potentials%has_overlap)
      system%has_transfer = all(potentials%has_transfer)
      system%max_prim = 1
      do t = 1, size(potentials)
         if (potentials(t)%n_shells > 0) system%max_prim = max(system%max_prim, maxval(potentials(t)%sh_np))
      end do

      allocate (packed%points(N_PT, sum(potentials%n_points)), source=0.0_dp)
      allocate (packed%lmo(N_OP, sum(potentials%n_lmo)), source=0.0_dp)
      allocate (packed%dynamic(N_DY, CASIMIR_N, sum(potentials%n_lmo)), source=0.0_dp)
      allocate (packed%point_at(size(potentials)), packed%lmo_at(size(potentials)), packed%orbital_at(size(potentials)))
      allocate (system%type_row(N_TY, size(potentials)))
      allocate (system%fock(max(1, sum(potentials%n_lmo**2))), system%energy(max(1, sum(potentials%n_occ))), source=0.0_dp)
      allocate (system%shell(N_SH, max(1, system%n_shells)), source=0)
      allocate (system%shell_e(system%max_prim, max(1, system%n_shells)), source=0.0_dp)
      allocate (system%shell_c(system%max_prim, max(1, system%n_shells)), source=0.0_dp)
      allocate (system%shell_bound(N_BD, max(1, system%n_shells)), source=0.0_dp)
      n_orbital = 0
      do t = 1, size(potentials)
         n_orbital = n_orbital + int(potentials(t)%nao, int64)*(potentials(t)%n_lmo + potentials(t)%n_mo)
      end do
      allocate (packed%orbitals(max(1_int64, n_orbital)), source=0.0_dp)

      n_orbital = 0
      n_fock = 0
      n_energy = 0
      s = 0
      do t = 1, size(potentials)
         associate (p => potentials(t))
            packed%point_at(t) = sum(potentials(:t - 1)%n_points)
            packed%lmo_at(t) = sum(potentials(:t - 1)%n_lmo)
            packed%orbital_at(t) = n_orbital
            system%type_row(:, t) = [n_fock, n_energy]
            call pack_points(p, packed%points(:, packed%point_at(t) + 1:packed%point_at(t) + p%n_points))
            call pack_lmo(p, packed%lmo(:, packed%lmo_at(t) + 1:packed%lmo_at(t) + p%n_lmo), &
                          packed%dynamic(:, :, packed%lmo_at(t) + 1:packed%lmo_at(t) + p%n_lmo))
            do k = 1, p%n_lmo
               if (p%has_overlap) then
                  packed%orbitals(n_orbital + 1:n_orbital + p%nao) = p%orbitals(:, k)
                  system%fock(n_fock + 1:n_fock + p%n_lmo) = p%fock(:, k)
               end if
               n_orbital = n_orbital + p%nao
               n_fock = n_fock + p%n_lmo
            end do
            do k = 1, p%n_mo
               if (p%has_transfer) packed%orbitals(n_orbital + 1:n_orbital + p%nao) = p%canonical(:, k)
               n_orbital = n_orbital + p%nao
            end do
            if (p%has_transfer) system%energy(n_energy + 1:n_energy + p%n_occ) = p%energy
            n_energy = n_energy + p%n_occ
            next = s + p%n_shells
            if (p%n_shells > 0) call pack_shells(p, system%shell(:, s + 1:next), system%shell_e(:, s + 1:next), &
                                                 system%shell_c(:, s + 1:next), system%shell_bound(:, s + 1:next))
            s = next
         end associate
      end do
   end subroutine pack_potentials

   subroutine pack_points(p, rows)
      type(trc_efp_potential_t), intent(in) :: p
      real(dp), intent(inout) :: rows(:, :)
      rows(PT_X:PT_X + 2, :) = p%points
      rows(PT_Q, :) = p%electronic + p%nuclear
      rows(PT_QE, :) = p%electronic
      rows(PT_QN, :) = p%nuclear
      if (p%has_screen) rows(PT_ALPHA, :) = p%screen
      rows(PT_D:PT_QUAD - 1, :) = p%dipole
      rows(PT_QUAD:PT_OCT - 1, :) = p%quadrupole
      rows(PT_OCT:PT_VALENCE - 1, :) = p%octupole
      if (allocated(p%valence)) rows(PT_VALENCE, :p%n_atoms) = p%valence
   end subroutine pack_points

   subroutine pack_lmo(p, rows, dynamic)
      type(trc_efp_potential_t), intent(in) :: p
      real(dp), intent(inout) :: rows(:, :), dynamic(:, :, :)
      integer :: k, f
      do k = 1, p%n_lmo
         if (p%has_static) then
            rows(OP_X:OP_X + 2, k) = p%static_points(:, k)
            rows(OP_POL:OP_CENTRE - 1, k) = reshape(p%static_pol(:, :, k), [9])
         end if
         if (.not. p%has_dynamic) cycle
         rows(OP_CENTRE:N_OP, k) = p%centroid(:, k)
         do f = 1, CASIMIR_N
            associate (a => p%dynamic_pol(:, :, k, f))
               dynamic(DY_ISO, f, k) = (a(1, 1) + a(2, 2) + a(3, 3))/3.0_dp
               dynamic(DY_POL:DY_DQ - 1, f, k) = reshape(a, [9])
            end associate
            if (p%has_quadquad) dynamic(DY_ISO_QQ, f, k) = isotropic_quadquad(p%quadquad(:, k, f))
            if (p%has_dipquad) dynamic(DY_DQ:N_DY, f, k) = p%dipquad(:, k, f)
         end do
      end do
   end subroutine pack_lmo

   pure function isotropic_quadquad(q) result(a)
      !! (1/5) sum_ijkl Q(i,j,k,l) [(d_ik d_jl + d_il d_jk)/2 - d_ij d_kl/3], which no rotation changes
      real(dp), intent(in) :: q(N_QUADQUAD)
      real(dp) :: a
      integer :: i, j
      a = 0.0_dp
      do i = 0, 2
         do j = 0, 2
            a = a + 0.5_dp*(q(30*i + 10*j + 1) + q(28*i + 12*j + 1)) - q(36*i + 4*j + 1)/3.0_dp
         end do
      end do
      a = a/5.0_dp
   end function isotropic_quadquad

   subroutine pack_shells(p, shell, e, c, bound)
      !! Grouped by class (l, primitives), so that the tasks that run side by side are alike
      type(trc_efp_potential_t), intent(in) :: p
      integer, intent(inout) :: shell(:, :)
      real(dp), intent(inout) :: e(:, :), c(:, :), bound(:, :)
      integer :: l, np, s, n, first, last, k
      n = 0
      do l = 0, EFP_LMAX
         do np = maxval(p%sh_np), 1, -1
            do s = 1, p%n_shells
               if (p%sh_l(s) /= l .or. p%sh_np(s) /= np) cycle
               n = n + 1
               shell(:, n) = [l, np, p%sh_ao(s) - 1, p%sh_atom(s) - 1]
               e(:np, n) = p%sh_e(:np, s)
               c(:np, n) = p%sh_c(:np, s)
               first = p%sh_ao(s)
               last = first + cart_ncart_of(l) - 1
               bound(BD_EXP, n) = minval(e(:np, n))
               bound(BD_SUM, n) = sum(abs(c(:np, n)))
               ! The norm over a shell's components hardly changes with the orientation.
               if (p%has_overlap) then
                  do k = 1, p%n_lmo
                     bound(BD_OCC, n) = max(bound(BD_OCC, n), norm2(p%orbitals(first:last, k)))
                  end do
               end if
               bound(BD_ALL, n) = bound(BD_OCC, n)
               if (.not. p%has_transfer) cycle
               do k = 1, p%n_mo
                  bound(BD_ALL, n) = max(bound(BD_ALL, n), norm2(p%canonical(first:last, k)))
                  if (k <= p%n_occ) bound(BD_OCC, n) = max(bound(BD_OCC, n), norm2(p%canonical(first:last, k)))
               end do
            end do
         end do
      end do
   end subroutine pack_shells

   subroutine cartesian_turns(rotation, turn)
      !! For each l the matrix D of a rotated shell, c' = D c: function p, evaluated at R^T r, is sum_q D(q, p) f_q(r)
      !!
      !! Each factor x, y or z of f_p becomes a linear form in r; their product is expanded one factor at a time. All
      !! components of a shell have one normalisation, so there are no other factors.
      real(dp), intent(in) :: rotation(3, 3)
      real(dp), intent(out) :: turn(EFP_MAX_CART, EFP_MAX_CART, 0:EFP_LMAX)
      real(dp) :: poly(0:EFP_LMAX, 0:EFP_LMAX), raised(0:EFP_LMAX, 0:EFP_LMAX)
         !! The coefficient of x^i y^j z^(degree - i - j)
      integer :: l, p, q, axis, k, degree, px, py, pz, i, j
      integer :: power(3)

      turn = 0.0_dp
      do l = 0, EFP_LMAX
         do p = 1, cart_ncart_of(l)
            call cart_perm_powers(l, p - 1, power(1), power(2), power(3))
            poly = 0.0_dp
            poly(0, 0) = 1.0_dp
            degree = 0
            do axis = 1, 3
               do k = 1, power(axis)
                  raised = 0.0_dp
                  do j = 0, degree
                     do i = 0, degree - j
                        raised(i + 1, j) = raised(i + 1, j) + rotation(1, axis)*poly(i, j)
                        raised(i, j + 1) = raised(i, j + 1) + rotation(2, axis)*poly(i, j)
                        raised(i, j) = raised(i, j) + rotation(3, axis)*poly(i, j)
                     end do
                  end do
                  poly = raised
                  degree = degree + 1
               end do
            end do
            do q = 1, cart_ncart_of(l)
               call cart_perm_powers(l, q - 1, px, py, pz)
               turn(q, p, l) = poly(px, py)
            end do
         end do
      end do
   end subroutine cartesian_turns

   subroutine place(system, packed, motion, turn)
      !! Map the system and fill the placed arrays on the device
      type(trc_efp_system_t), intent(inout) :: system
      type(packed_t), intent(in) :: packed
      real(dp), intent(in) :: motion(:, :), turn(:, :, :, :)
      integer, allocatable :: orbital_owner(:)
         !! The fragment of each orbital column, localised and canonical
      integer, allocatable :: orbital_first(:)
         !! Orbital columns before each fragment's
      integer :: f, n

      allocate (orbital_first(system%n_fragments))
      n = 0
      do f = 1, system%n_fragments
         associate (row => system%fragment(:, f))
            system%point_owner(row(FR_POINT) + 1:row(FR_POINT) + row(FR_NPOINT)) = f
            system%lmo_owner(row(FR_LMO) + 1:row(FR_LMO) + row(FR_NLMO)) = f
            orbital_first(f) = n
            n = n + row(FR_NLMO) + row(FR_NMO)
         end associate
      end do
      allocate (orbital_owner(n))
      do f = 1, system%n_fragments
         associate (row => system%fragment(:, f))
            orbital_owner(orbital_first(f) + 1:orbital_first(f) + row(FR_NLMO) + row(FR_NMO)) = f
         end associate
      end do

      !$acc enter data copyin(system%fragment, system%type_row, system%orbital_at, system%point_owner)
      !$acc enter data copyin(system%lmo_owner, system%centre)
      !$acc enter data copyin(system%shell, system%shell_e, system%shell_c, system%shell_bound, system%fock, system%energy)
      !$acc enter data create(system%points, system%lmo, system%dynamic, system%orbitals)
      system%mapped = .true.
      call place_rows(system%n_fragments, system%fragment, size(packed%point_at), packed%point_at, packed%lmo_at, motion, &
                      size(packed%points, 2), packed%points, size(packed%lmo, 2), packed%lmo, packed%dynamic, &
                      system%n_points, system%point_owner, system%points, system%n_lmo, system%lmo_owner, system%lmo, &
                      system%dynamic)
      if (n > 0) then
         call place_orbitals(n, orbital_owner, orbital_first, system%n_fragments, system%fragment, system%orbital_at, &
                             size(packed%orbital_at), packed%orbital_at, size(system%shell, 2), system%shell, turn, &
                             size(packed%orbitals, kind=int64), packed%orbitals, size(system%orbitals, kind=int64), &
                             system%orbitals)
      end if
   end subroutine place

   subroutine place_rows(n_fragments, fragment, n_types, point_at, lmo_at, motion, n_own_points, own_points, n_own_lmo, &
                         own_lmo, own_dynamic, n_points, point_owner, points, n_lmo, lmo_owner, lmo, dynamic)
      !! One launch for the points and one for the orbitals' tensors
      integer, intent(in) :: n_fragments, n_types, n_own_points, n_own_lmo, n_points, n_lmo
      integer, intent(in) :: fragment(N_FR, n_fragments), point_at(n_types), lmo_at(n_types)
      real(dp), intent(in) :: motion(N_MOTION, n_fragments)
      real(dp), intent(in) :: own_points(N_PT, n_own_points), own_lmo(N_OP, n_own_lmo)
      real(dp), intent(in) :: own_dynamic(N_DY, CASIMIR_N, n_own_lmo)
      integer, intent(in) :: point_owner(n_points), lmo_owner(n_lmo)
      real(dp), intent(inout) :: points(N_PT, n_points), lmo(N_OP, n_lmo), dynamic(N_DY, CASIMIR_N, n_lmo)
      integer :: i

      !$acc enter data copyin(point_at, lmo_at, motion, own_points, own_lmo, own_dynamic)
      do concurrent(i=1:n_points)
         call place_point_item(TRC_DC_INDEX(i), n_fragments, fragment, n_types, point_at, motion, n_own_points, own_points, &
                               n_points, point_owner, points)
      end do
      do concurrent(i=1:n_lmo)
         call place_lmo_item(TRC_DC_INDEX(i), n_fragments, fragment, n_types, lmo_at, motion, n_own_lmo, own_lmo, &
                             own_dynamic, n_lmo, lmo_owner, lmo, dynamic)
      end do
      !$acc exit data delete(point_at, lmo_at, motion, own_points, own_lmo, own_dynamic)
   end subroutine place_rows

   pure subroutine move(motion, own, placed)
      !! R x + shift
      !$acc routine seq
      real(dp), intent(in) :: motion(N_MOTION), own(3)
      real(dp), intent(out) :: placed(3)
      integer :: c
      do c = 1, 3
         placed(c) = motion(c)*own(1) + motion(c + 3)*own(2) + motion(c + 6)*own(3) + motion(c + 9)
      end do
   end subroutine move

   pure subroutine turn_index(motion, stride, n, t)
      !! t(.., c, ..) <- sum_d R(c, d) t(.., d, ..), for the index whose neighbours are `stride` elements apart
      !$acc routine seq
      real(dp), intent(in) :: motion(N_MOTION)
      integer, intent(in) :: stride, n
      real(dp), intent(inout) :: t(n)
      real(dp) :: x, y, z
      integer :: k, base, c
      do k = 1, n/3
         base = mod(k - 1, stride) + ((k - 1)/stride)*3*stride
         x = t(base + 1)
         y = t(base + 1 + stride)
         z = t(base + 1 + 2*stride)
         do c = 1, 3
            t(base + 1 + (c - 1)*stride) = motion(c)*x + motion(c + 3)*y + motion(c + 6)*z
         end do
      end do
   end subroutine turn_index

   pure subroutine place_point_item(i, n_fragments, fragment, n_types, point_at, motion, n_own, own, n_points, owner, points)
      !$acc routine seq
      integer, intent(in) :: i, n_fragments, n_types, n_own, n_points
      integer, intent(in) :: fragment(N_FR, n_fragments), point_at(n_types), owner(n_points)
      real(dp), intent(in) :: motion(N_MOTION, n_fragments), own(N_PT, n_own)
      real(dp), intent(inout) :: points(N_PT, n_points)
      real(dp) :: t(N_DIPQUAD)
      integer :: f, k, c

      f = owner(i)
      k = point_at(fragment(FR_TYPE, f)) + i - fragment(FR_POINT, f)
      do c = 1, N_PT
         points(c, i) = own(c, k)
      end do
      call move(motion(1, f), own(PT_X, k), points(PT_X, i))
      do c = 1, 3
         t(c) = own(PT_D - 1 + c, k)
      end do
      call turn_index(motion(1, f), 1, 3, t)
      do c = 1, 3
         points(PT_D - 1 + c, i) = t(c)
      end do

      ! XX YY ZZ XY XZ YZ from and to the full tensor
      t(1) = own(PT_QUAD, k)
      t(5) = own(PT_QUAD + 1, k)
      t(9) = own(PT_QUAD + 2, k)
      t(2) = own(PT_QUAD + 3, k)
      t(3) = own(PT_QUAD + 4, k)
      t(6) = own(PT_QUAD + 5, k)
      t(4) = t(2)
      t(7) = t(3)
      t(8) = t(6)
      call turn_index(motion(1, f), 1, 9, t)
      call turn_index(motion(1, f), 3, 9, t)
      points(PT_QUAD, i) = t(1)
      points(PT_QUAD + 1, i) = t(5)
      points(PT_QUAD + 2, i) = t(9)
      points(PT_QUAD + 3, i) = t(4)
      points(PT_QUAD + 4, i) = t(7)
      points(PT_QUAD + 5, i) = t(8)

      ! XXX YYY ZZZ XXY XXZ XYY YYZ XZZ YZZ XYZ; element (a, b, c) of the full tensor is t(a + 3 b + 9 c - 12)
      t(1) = own(PT_OCT, k)
      t(14) = own(PT_OCT + 1, k)
      t(27) = own(PT_OCT + 2, k)
      t(10) = own(PT_OCT + 3, k)
      t(4) = t(10)
      t(2) = t(10)
      t(19) = own(PT_OCT + 4, k)
      t(7) = t(19)
      t(3) = t(19)
      t(13) = own(PT_OCT + 5, k)
      t(11) = t(13)
      t(5) = t(13)
      t(23) = own(PT_OCT + 6, k)
      t(17) = t(23)
      t(15) = t(23)
      t(25) = own(PT_OCT + 7, k)
      t(21) = t(25)
      t(9) = t(25)
      t(26) = own(PT_OCT + 8, k)
      t(24) = t(26)
      t(18) = t(26)
      t(22) = own(PT_OCT + 9, k)
      t(20) = t(22)
      t(16) = t(22)
      t(12) = t(22)
      t(8) = t(22)
      t(6) = t(22)
      call turn_index(motion(1, f), 1, 27, t)
      call turn_index(motion(1, f), 3, 27, t)
      call turn_index(motion(1, f), 9, 27, t)
      points(PT_OCT, i) = t(1)
      points(PT_OCT + 1, i) = t(14)
      points(PT_OCT + 2, i) = t(27)
      points(PT_OCT + 3, i) = t(10)
      points(PT_OCT + 4, i) = t(19)
      points(PT_OCT + 5, i) = t(13)
      points(PT_OCT + 6, i) = t(23)
      points(PT_OCT + 7, i) = t(25)
      points(PT_OCT + 8, i) = t(26)
      points(PT_OCT + 9, i) = t(22)
   end subroutine place_point_item

   pure subroutine place_lmo_item(i, n_fragments, fragment, n_types, lmo_at, motion, n_own, own, own_dynamic, n_lmo, owner, &
                                  lmo, dynamic)
      !$acc routine seq
      integer, intent(in) :: i, n_fragments, n_types, n_own, n_lmo
      integer, intent(in) :: fragment(N_FR, n_fragments), lmo_at(n_types), owner(n_lmo)
      real(dp), intent(in) :: motion(N_MOTION, n_fragments), own(N_OP, n_own), own_dynamic(N_DY, CASIMIR_N, n_own)
      real(dp), intent(inout) :: lmo(N_OP, n_lmo), dynamic(N_DY, CASIMIR_N, n_lmo)
      real(dp) :: t(N_DIPQUAD)
      integer :: f, k, c, w

      f = owner(i)
      k = lmo_at(fragment(FR_TYPE, f)) + i - fragment(FR_LMO, f)
      call move(motion(1, f), own(OP_X, k), lmo(OP_X, i))
      call move(motion(1, f), own(OP_CENTRE, k), lmo(OP_CENTRE, i))
      do c = 1, 9
         t(c) = own(OP_POL - 1 + c, k)
      end do
      call turn_index(motion(1, f), 1, 9, t)
      call turn_index(motion(1, f), 3, 9, t)
      do c = 1, 9
         lmo(OP_POL - 1 + c, i) = t(c)
      end do
      do w = 1, CASIMIR_N
         dynamic(DY_ISO, w, i) = own_dynamic(DY_ISO, w, k)
         dynamic(DY_ISO_QQ, w, i) = own_dynamic(DY_ISO_QQ, w, k)
         do c = 1, 9
            t(c) = own_dynamic(DY_POL - 1 + c, w, k)
         end do
         call turn_index(motion(1, f), 1, 9, t)
         call turn_index(motion(1, f), 3, 9, t)
         do c = 1, 9
            dynamic(DY_POL - 1 + c, w, i) = t(c)
         end do
         do c = 1, N_DIPQUAD
            t(c) = own_dynamic(DY_DQ - 1 + c, w, k)
         end do
         call turn_index(motion(1, f), 1, N_DIPQUAD, t)
         call turn_index(motion(1, f), 3, N_DIPQUAD, t)
         call turn_index(motion(1, f), 9, N_DIPQUAD, t)
         do c = 1, N_DIPQUAD
            dynamic(DY_DQ - 1 + c, w, i) = t(c)
         end do
      end do
   end subroutine place_lmo_item

   subroutine place_orbitals(n, owner, first, n_fragments, fragment, orbital_at, n_types, own_at, n_shells, shell, turn, &
                             n_own, own, n_placed, placed)
      !! One launch, an item for each orbital
      integer, intent(in) :: n, n_fragments, n_types, n_shells
      integer(int64), intent(in) :: n_own, n_placed
      integer, intent(in) :: owner(n), first(n_fragments), fragment(N_FR, n_fragments), shell(N_SH, n_shells)
      integer(int64), intent(in) :: orbital_at(2, n_fragments), own_at(n_types)
      real(dp), intent(in) :: turn(EFP_MAX_CART, EFP_MAX_CART, 0:EFP_LMAX, n_fragments), own(n_own)
      real(dp), intent(inout) :: placed(n_placed)
      integer :: i

      !$acc enter data copyin(owner, first, own_at, turn, own)
      do concurrent(i=1:n)
         call place_orbital_item(TRC_DC_INDEX(i), n, owner, first, n_fragments, fragment, orbital_at, n_types, own_at, &
                                 n_shells, shell, turn, n_own, own, n_placed, placed)
      end do
      !$acc exit data delete(owner, first, own_at, turn, own)
   end subroutine place_orbitals

   pure subroutine place_orbital_item(i, n, owner, first, n_fragments, fragment, orbital_at, n_types, own_at, n_shells, &
                                      shell, turn, n_own, own, n_placed, placed)
      !$acc routine seq
      integer, intent(in) :: i, n, n_fragments, n_types, n_shells
      integer(int64), intent(in) :: n_own, n_placed
      integer, intent(in) :: owner(n), first(n_fragments), fragment(N_FR, n_fragments), shell(N_SH, n_shells)
      integer(int64), intent(in) :: orbital_at(2, n_fragments), own_at(n_types)
      real(dp), intent(in) :: turn(EFP_MAX_CART, EFP_MAX_CART, 0:EFP_LMAX, n_fragments), own(n_own)
      real(dp), intent(inout) :: placed(n_placed)
      real(dp) :: value
      integer(int64) :: from, to, column
      integer :: f, s, l, p, q, nc, ao

      f = owner(i)
      column = int(i - first(f) - 1, int64)*fragment(FR_NAO, f)
      from = own_at(fragment(FR_TYPE, f)) + column
      to = orbital_at(1, f) + column
      do s = fragment(FR_SHELL, f) + 1, fragment(FR_SHELL, f) + fragment(FR_NSHELL, f)
         l = shell(SH_L, s)
         ao = shell(SH_AO, s)
         nc = (l + 1)*(l + 2)/2
         do q = 1, nc
            value = 0.0_dp
            do p = 1, nc
               value = value + turn(q, p, l, f)*own(from + ao + p)
            end do
            placed(to + ao + q) = value
         end do
      end do
   end subroutine place_orbital_item

end module trc_efp_system
