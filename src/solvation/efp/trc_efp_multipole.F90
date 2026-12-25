!
! The electrostatic and polarisation energies of placed fragments.
!
! The formulas are metalquicha's (mqc_czt_efp_interaction, MIT), which follow GAMESS: the ranks of the expansion, the
! penetration correction, the field truncated at the quadrupole and the damping of the induction field.
#include "inc/trc_dc_index.inc"

module trc_efp_multipole
   !! The two terms of an EFP2 energy that need only points: multipoles with charge penetration, and the dipoles induced at
   !! the orbital centroids, solved together for all fragments.
   !!
   !! **Launches.** Every sum here is over pairs of points on different fragments. The item is one point against a run of
   !! `tile` partners, so one flat launch covers a dimer and a cluster, and no loop over fragments remains. A symmetric sum
   !! takes for point a the n/2 points behind it, cyclically, which visits each pair once and gives every item equal work.
   use pic_types, only: dp, int64
   use pic_logger, only: logger => global_logger
   use pic_strings, only: to_string
   use trc_efp_potential, only: N_QUADRUPOLE, N_OCTUPOLE
   use trc_efp_system, only: trc_efp_system_t, N_PT, N_OP, N_FR, FR_POINT, FR_NPOINT, PT_X, PT_Q, PT_QE, PT_QN, &
                             PT_ALPHA, PT_D, PT_QUAD, PT_OCT, OP_X, OP_POL
   use trc_error, only: error_t, ERROR_GENERIC
   use trc_linalg, only: trc_linalg_t
   implicit none
   private

   public :: efp_multipole_electrostatics
   public :: efp_multipole_pairs
   public :: efp_multipole_field
   public :: efp_multipole_induction
   public :: efp_multipole_tile
   public :: efp_induction_t

   type :: efp_induction_t
      real(dp) :: damping = 0.0_dp
         !! 1/Bohr^2, the a of 1 - exp(-a r^2)(1 + a r^2) on every field between two fragments; zero is none
      real(dp) :: tolerance = 1.0e-12_dp
         !! e Bohr, on the norm of the last change of all dipoles
      integer :: max_iterations = 200
      logical :: transposed = .false.
         !! Solve with the transposed polarisabilities: the second set of dipoles the gradient needs, not an energy
   end type efp_induction_t

   real(dp), parameter :: CLOSE_EXPONENTS = 1.0e-5_dp
      !! 1/Bohr. Closer screening exponents count as equal: the published threshold (Sattasathuchana et al., J. Chem.
      !! Theory Comput. 20, 2445 (2024)), below which the first point's serves for both
   real(dp), parameter :: LARGEST_DAMPING = 2.0_dp
      !! 1/Bohr^2. A larger induction damping acts inside one atom; GAMESS takes it, like zero, as no damping

contains

   pure function efp_multipole_tile(n, partners) result(tile)
      !! Partners per item, such that `n` points make about a million items at most: enough to fill a device, and an index
      !! that fits a default integer
      integer, intent(in) :: n, partners
      integer :: tile
      integer, parameter :: SMALLEST = 16
      integer(int64), parameter :: ITEMS = 1048576_int64
      tile = max(SMALLEST, int(int(n, int64)*partners/ITEMS) + 1)
   end function efp_multipole_tile

   ! ------------------------------------------------------------------------------------------------- electrostatics

   function efp_multipole_electrostatics(system) result(energy)
      !! Charge-charge to quadrupole-quadrupole, and charge-octupole, with the charge penetration if every potential has
      !! screening exponents
      type(trc_efp_system_t), intent(in) :: system
      real(dp) :: energy
      real(dp), allocatable :: part(:)
      integer :: tile, n_tiles

      energy = 0.0_dp
      if (system%n_points < 2) return
      tile = efp_multipole_tile(system%n_points, system%n_points/2)
      n_tiles = (system%n_points/2 + tile - 1)/tile
      allocate (part(system%n_points), source=0.0_dp)
      call electrostatics_launch(system%n_points*n_tiles, tile, system%has_screen, system%n_points, system%points, &
                                 system%point_owner, part)
      energy = sum(part)
   end function efp_multipole_electrostatics

   subroutine electrostatics_launch(n_task, tile, screened, n, points, owner, part)
      integer, intent(in) :: n_task, tile, n
      logical, intent(in) :: screened
      real(dp), intent(in) :: points(N_PT, n)
      integer, intent(in) :: owner(n)
      real(dp), intent(inout) :: part(n)
      integer :: t
      !$acc enter data copyin(part)
      do concurrent(t=1:n_task)
         call electrostatics_item(TRC_DC_INDEX(t), tile, screened, n, points, owner, part)
      end do
      !$acc update self(part)
      !$acc exit data delete(part)
   end subroutine electrostatics_launch

   pure subroutine electrostatics_item(t, tile, screened, n, points, owner, part)
      !! Point a with the partners a + first .. a + last. The energy goes to the slot of a, which its few items share.
      !$acc routine seq
      integer, intent(in) :: t, tile, n
      logical, intent(in) :: screened
      real(dp), intent(in) :: points(N_PT, n)
      integer, intent(in) :: owner(n)
      real(dp), intent(inout) :: part(n)
      real(dp) :: energy, pair
      integer :: a, b, k, first, last

      a = mod(t - 1, n) + 1
      first = ((t - 1)/n)*tile + 1
      last = min(first + tile - 1, n/2)
      ! With an even count the farthest partner is seen from both ends.
      if (mod(n, 2) == 0 .and. a > n/2) last = min(last, n/2 - 1)
      energy = 0.0_dp
      do k = first, last
         b = mod(a + k - 1, n) + 1
         if (owner(a) == owner(b)) cycle
         ! In index order: of two nearly equal screening exponents the first point's is used.
         call point_pair(points(1, min(a, b)), points(1, max(a, b)), screened, pair)
         energy = energy + pair
      end do
      !$acc atomic update
      part(a) = part(a) + energy
   end subroutine electrostatics_item

   function efp_multipole_pairs(system, pairs) result(energy)
      !! The part of `efp_multipole_electrostatics`, without the charge penetration, that is between the fragments
      !! `pairs(:, k)`, over all k
      type(trc_efp_system_t), intent(in) :: system
      integer, intent(in) :: pairs(:, :)
      real(dp) :: energy
      integer, allocatable :: task(:, :)
      real(dp), allocatable :: part(:)
      integer :: k, i, n

      energy = 0.0_dp
      n = sum(system%fragment(FR_NPOINT, pairs(1, :)))
      if (n == 0) return
      allocate (task(2, n), part(n))
      n = 0
      do k = 1, size(pairs, 2)
         associate (row => system%fragment(:, pairs(1, k)))
            do i = 1, row(FR_NPOINT)
               task(:, n + i) = [row(FR_POINT) + i, pairs(2, k)]
            end do
            n = n + row(FR_NPOINT)
         end associate
      end do
      call pairs_launch(n, task, system%n_fragments, system%fragment, system%n_points, system%points, part)
      energy = sum(part)
   end function efp_multipole_pairs

   subroutine pairs_launch(n_task, task, n_fragments, fragment, n, points, part)
      integer, intent(in) :: n_task, n_fragments, n
      integer, intent(in) :: task(2, n_task), fragment(N_FR, n_fragments)
      real(dp), intent(in) :: points(N_PT, n)
      real(dp), intent(out) :: part(n_task)
      integer :: t
      !$acc enter data copyin(task) create(part)
      do concurrent(t=1:n_task)
         call pairs_item(TRC_DC_INDEX(t), n_task, task, n_fragments, fragment, n, points, part)
      end do
      !$acc update self(part)
      !$acc exit data delete(task, part)
   end subroutine pairs_launch

   pure subroutine pairs_item(t, n_task, task, n_fragments, fragment, n, points, part)
      !! A point with all points of another fragment
      !$acc routine seq
      integer, intent(in) :: t, n_task, n_fragments, n
      integer, intent(in) :: task(2, n_task), fragment(N_FR, n_fragments)
      real(dp), intent(in) :: points(N_PT, n)
      real(dp), intent(inout) :: part(n_task)
      real(dp) :: energy, pair
      integer :: a, b, first
      a = task(1, t)
      first = fragment(FR_POINT, task(2, t))
      energy = 0.0_dp
      do b = first + 1, first + fragment(FR_NPOINT, task(2, t))
         call point_pair(points(1, a), points(1, b), .false., pair)
         energy = energy + pair
      end do
      part(t) = energy
   end subroutine pairs_item

   pure subroutine point_pair(a, b, screened, e)
      !! Two expansion points. `r` runs from a to b, and the antisymmetry of the odd ranks is the sign of `r`.
      !!
      !! The ranks are GAMESS's: up to quadrupole-quadrupole, and of the octupole only its term with a charge. The octupole is
      !! used as stored, for the tensor it meets is traceless.
      !$acc routine seq
      real(dp), intent(in) :: a(N_PT), b(N_PT)
      logical, intent(in) :: screened
      real(dp), intent(out) :: e
      real(dp) :: r(3), qar(3), qbr(3)
      real(dp) :: r2, inv, inv2, inv3, inv5, inv7, inv9
      real(dp) :: ra, rb, dd, raar, rbbr, tra, trb, aqb, bqa, aabb, qq, oa, ob

      r(1) = b(PT_X) - a(PT_X)
      r(2) = b(PT_X + 1) - a(PT_X + 1)
      r(3) = b(PT_X + 2) - a(PT_X + 2)
      r2 = r(1)*r(1) + r(2)*r(2) + r(3)*r(3)
      inv = 1.0_dp/sqrt(r2)
      inv2 = inv*inv
      inv3 = inv*inv2
      inv5 = inv3*inv2
      inv7 = inv5*inv2
      inv9 = inv7*inv2

      ra = r(1)*a(PT_D) + r(2)*a(PT_D + 1) + r(3)*a(PT_D + 2)
      rb = r(1)*b(PT_D) + r(2)*b(PT_D + 1) + r(3)*b(PT_D + 2)
      dd = a(PT_D)*b(PT_D) + a(PT_D + 1)*b(PT_D + 1) + a(PT_D + 2)*b(PT_D + 2)
      call quadrupole_times(a(PT_QUAD), r, qar)
      call quadrupole_times(b(PT_QUAD), r, qbr)
      raar = r(1)*qar(1) + r(2)*qar(2) + r(3)*qar(3)
      rbbr = r(1)*qbr(1) + r(2)*qbr(2) + r(3)*qbr(3)
      tra = a(PT_QUAD) + a(PT_QUAD + 1) + a(PT_QUAD + 2)
      trb = b(PT_QUAD) + b(PT_QUAD + 1) + b(PT_QUAD + 2)
      aqb = a(PT_D)*qbr(1) + a(PT_D + 1)*qbr(2) + a(PT_D + 2)*qbr(3)
      bqa = b(PT_D)*qar(1) + b(PT_D + 1)*qar(2) + b(PT_D + 2)*qar(3)
      aabb = qar(1)*qbr(1) + qar(2)*qbr(2) + qar(3)*qbr(3)
      qq = a(PT_QUAD)*b(PT_QUAD) + a(PT_QUAD + 1)*b(PT_QUAD + 1) + a(PT_QUAD + 2)*b(PT_QUAD + 2) &
           + 2.0_dp*(a(PT_QUAD + 3)*b(PT_QUAD + 3) + a(PT_QUAD + 4)*b(PT_QUAD + 4) + a(PT_QUAD + 5)*b(PT_QUAD + 5))

      ! charge-charge, charge-dipole, dipole-dipole
      e = a(PT_Q)*b(PT_Q)*inv + (b(PT_Q)*ra - a(PT_Q)*rb + dd)*inv3 - 3.0_dp*ra*rb*inv5
      ! charge-quadrupole
      e = e + 0.5_dp*(a(PT_Q)*(3.0_dp*rbbr - r2*trb) + b(PT_Q)*(3.0_dp*raar - r2*tra))*inv5
      ! dipole-quadrupole
      e = e + 0.5_dp*(15.0_dp*(ra*rbbr - rb*raar) - 3.0_dp*r2*(ra*trb - rb*tra + 2.0_dp*(aqb - bqa)))*inv7
      ! quadrupole-quadrupole
      e = e + 0.25_dp*(105.0_dp*raar*rbbr - 15.0_dp*r2*(raar*trb + tra*rbbr + 4.0_dp*aabb) &
                       + 3.0_dp*r2*r2*(tra*trb + 2.0_dp*qq))*inv9
      ! charge-octupole
      call octupole_contraction(a(PT_OCT), r, r2, oa)
      call octupole_contraction(b(PT_OCT), r, r2, ob)
      e = e + (b(PT_Q)*oa - a(PT_Q)*ob)*inv7/6.0_dp
      if (screened) e = e + penetration(a, b, r2*inv)
   end subroutine point_pair

   pure subroutine quadrupole_times(q, r, qr)
      !! XX YY ZZ XY XZ YZ times a vector
      !$acc routine seq
      real(dp), intent(in) :: q(N_QUADRUPOLE), r(3)
      real(dp), intent(out) :: qr(3)
      qr(1) = q(1)*r(1) + q(4)*r(2) + q(5)*r(3)
      qr(2) = q(4)*r(1) + q(2)*r(2) + q(6)*r(3)
      qr(3) = q(5)*r(1) + q(6)*r(2) + q(3)*r(3)
   end subroutine quadrupole_times

   pure subroutine octupole_contraction(o, r, r2, value)
      !! 15 O:rrr - 9 r^2 r.tr(O), for O in the order XXX YYY ZZZ XXY XXZ XYY YYZ XZZ YZZ XYZ
      !$acc routine seq
      real(dp), intent(in) :: r2
      real(dp), intent(in) :: o(N_OCTUPOLE), r(3)
      real(dp), intent(out) :: value
      real(dp) :: x, y, z
      x = r(1)
      y = r(2)
      z = r(3)
      value = 15.0_dp*(o(1)*x*x*x + o(2)*y*y*y + o(3)*z*z*z &
                       + 3.0_dp*(o(4)*x*x*y + o(5)*x*x*z + o(6)*x*y*y + o(7)*y*y*z + o(8)*x*z*z + o(9)*y*z*z) &
                       + 6.0_dp*o(10)*x*y*z) &
              - 9.0_dp*r2*(x*(o(1) + o(6) + o(8)) + y*(o(2) + o(4) + o(9)) + z*(o(3) + o(5) + o(7)))
   end subroutine octupole_contraction

   pure function penetration(a, b, r) result(e)
      !! What smearing the electronic monopoles changes in the charge-charge energy (Slipchenko and Gordon, J. Comput. Chem.
      !! 28, 276 (2007)). A monopole q with exponent x has the potential q (1 - exp(-x r))/r; a nucleus stays a point.
      !$acc routine seq
      real(dp), intent(in) :: r
      real(dp), intent(in) :: a(N_PT), b(N_PT)
      real(dp) :: e, x, y, ex, ey, both
      x = a(PT_ALPHA)
      y = b(PT_ALPHA)
      if (abs(x - y) < CLOSE_EXPONENTS) y = x
      ex = exp(-x*r)
      ey = exp(-y*r)
      if (abs(x - y) < CLOSE_EXPONENTS) then
         both = -(1.0_dp + 0.5_dp*x*r)*ex
      else
         both = -(y*y*ex - x*x*ey)/(y*y - x*x)
      end if
      e = (a(PT_QE)*b(PT_QE)*both - a(PT_QE)*b(PT_QN)*ex - a(PT_QN)*b(PT_QE)*ey)/r
   end function penetration

   ! ----------------------------------------------------------------------------------------------- induced dipoles

   pure function damping_factor(a, r2) result(f)
      !! 1 - exp(-a r^2)(1 + a r^2), on every field between two fragments
      !$acc routine seq
      real(dp), intent(in) :: a, r2
      real(dp) :: f
      f = 1.0_dp
      if (a > 0.0_dp .and. a <= LARGEST_DAMPING) f = 1.0_dp - (1.0_dp + a*r2)*exp(-a*r2)
   end function damping_factor

   subroutine efp_multipole_field(system, damping, field)
      !! The field of the other fragments' charges, dipoles and quadrupoles at every polarisable point. `field`, (3, n_lmo),
      !! is on the device already; only that copy is set.
      type(trc_efp_system_t), intent(in) :: system
      real(dp), intent(in) :: damping
         !! See `efp_induction_t`
      real(dp), intent(inout), contiguous :: field(:, :)
      integer :: tile
      tile = efp_multipole_tile(system%n_lmo, system%n_points)
      call field_launch(system%n_lmo*((system%n_points + tile - 1)/tile), tile, damping, system%n_points, system%points, &
                        system%point_owner, system%n_lmo, system%lmo, system%lmo_owner, field)
   end subroutine efp_multipole_field

   subroutine field_launch(n_task, tile, damping, n_points, points, owner, n, lmo, lmo_owner, field)
      integer, intent(in) :: n_task, tile, n_points, n
      real(dp), intent(in) :: damping
      real(dp), intent(in) :: points(N_PT, n_points), lmo(N_OP, n)
      integer, intent(in) :: owner(n_points), lmo_owner(n)
      real(dp), intent(inout) :: field(3, n)
      integer :: t
      do concurrent(t=1:3*n)
         field(mod(t - 1, 3) + 1, (t - 1)/3 + 1) = 0.0_dp
      end do
      do concurrent(t=1:n_task)
         call field_item(TRC_DC_INDEX(t), tile, damping, n_points, points, owner, n, lmo, lmo_owner, field)
      end do
   end subroutine field_launch

   pure subroutine field_item(t, tile, damping, n_points, points, owner, n, lmo, lmo_owner, field)
      !! One polarisable point and a run of sources
      !$acc routine seq
      integer, intent(in) :: t, tile, n_points, n
      real(dp), intent(in) :: damping
      real(dp), intent(in) :: points(N_PT, n_points), lmo(N_OP, n)
      integer, intent(in) :: owner(n_points), lmo_owner(n)
      real(dp), intent(inout) :: field(3, n)
      real(dp) :: f(3), r(3), qr(3)
      real(dp) :: r2, inv2, inv3, inv5, inv7, dr, rqr, trace, along, damp
      integer :: i, k, c, first

      i = mod(t - 1, n) + 1
      first = ((t - 1)/n)*tile + 1
      f(1) = 0.0_dp
      f(2) = 0.0_dp
      f(3) = 0.0_dp
      do k = first, min(first + tile - 1, n_points)
         if (owner(k) == lmo_owner(i)) cycle
         r(1) = lmo(OP_X, i) - points(PT_X, k)
         r(2) = lmo(OP_X + 1, i) - points(PT_X + 1, k)
         r(3) = lmo(OP_X + 2, i) - points(PT_X + 2, k)
         r2 = r(1)*r(1) + r(2)*r(2) + r(3)*r(3)
         inv2 = 1.0_dp/r2
         inv3 = inv2*sqrt(inv2)
         inv5 = inv3*inv2
         inv7 = inv5*inv2
         dr = points(PT_D, k)*r(1) + points(PT_D + 1, k)*r(2) + points(PT_D + 2, k)*r(3)
         call quadrupole_times(points(PT_QUAD, k), r, qr)
         rqr = r(1)*qr(1) + r(2)*qr(2) + r(3)*qr(3)
         trace = points(PT_QUAD, k) + points(PT_QUAD + 1, k) + points(PT_QUAD + 2, k)
         damp = damping_factor(damping, r2)
         ! The part along r of the charge, the dipole and the quadrupole
         along = points(PT_Q, k)*inv3 + 3.0_dp*dr*inv5 + 0.5_dp*(15.0_dp*rqr - 3.0_dp*r2*trace)*inv7
         do c = 1, 3
            f(c) = f(c) + damp*(along*r(c) - points(PT_D - 1 + c, k)*inv3 - 3.0_dp*qr(c)*inv5)
         end do
      end do
      do c = 1, 3
         !$acc atomic update
         field(c, i) = field(c, i) + f(c)
      end do
   end subroutine field_item

   subroutine efp_multipole_induction(system, lp, settings, field, dipole, energy, iterations, error)
      !! The induced dipoles mu = alpha (field + sum T mu), by Jacobi iteration, and E = -1/2 sum mu . field
      !!
      !! `field` is the static field (`efp_multipole_field`) and stays as it is; both arrays are (3, n_lmo) and on the device.
      !! Only the norm of a sweep's change comes to the host. The change converges like a geometric series, so a system whose
      !! dipoles polarise each other without bound is told from a slow one by the change itself: it is reported.
      type(trc_efp_system_t), intent(in) :: system
      type(trc_linalg_t), intent(in) :: lp
      type(efp_induction_t), intent(in) :: settings
      real(dp), intent(in), contiguous :: field(:, :)
      real(dp), intent(inout), contiguous :: dipole(:, :)
      real(dp), intent(out) :: energy
      integer, intent(out) :: iterations
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: total(:, :), change(:, :)
      real(dp) :: norm
      integer :: tile, n, n_task, row, column

      ! The strides of a tensor's element (c, k) in `lmo`
      row = 1
      column = 3
      if (settings%transposed) then
         row = 3
         column = 1
      end if

      n = system%n_lmo
      tile = efp_multipole_tile(n, n)
      n_task = n*((n + tile - 1)/tile)
      allocate (total(3, n), change(3, n))
      !$acc enter data create(total, change)
      call zero_vector(n, dipole)
      norm = huge(1.0_dp)
      energy = 0.0_dp
      iterations = 0
      do while (iterations < settings%max_iterations)
         iterations = iterations + 1
         call induction_sweep(n_task, tile, settings%damping, n, system%lmo, system%lmo_owner, field, row, column, &
                              dipole, total, change)
         norm = sqrt(lp%dot(3*n, change, change))
         if (norm < settings%tolerance) exit
         ! A NaN too: no further sweep can mend it.
         if (.not. norm < 1.0e10_dp) exit
      end do
      if (norm < settings%tolerance) then
         energy = -0.5_dp*lp%dot(3*n, dipole, field)
      else
         call error%set(ERROR_GENERIC, "fragment interaction: the induced dipoles did not converge in "// &
                        to_string(iterations)//" sweeps (last change "//to_string(norm)//" e Bohr); fragments this close "// &
                        "may need the damping of the induction field")
      end if
      !$acc exit data delete(total, change)
      call logger%verbose("  efp: induced dipoles in "//to_string(iterations)//" sweeps, last change "//to_string(norm))
   end subroutine efp_multipole_induction

   subroutine zero_vector(n, x)
      integer, intent(in) :: n
      real(dp), intent(inout) :: x(3*n)
      integer :: i
      do concurrent(i=1:3*n)
         x(i) = 0.0_dp
      end do
   end subroutine zero_vector

   subroutine induction_sweep(n_task, tile, damping, n, lmo, owner, field, row, column, dipole, total, change)
      !! The field of all dipoles, then every dipole from its field
      integer, intent(in) :: n_task, tile, n, row, column
      real(dp), intent(in) :: damping
      real(dp), intent(in) :: lmo(N_OP, n), field(3*n)
      integer, intent(in) :: owner(n)
      real(dp), intent(inout) :: dipole(3, n), total(3*n), change(3, n)
      integer :: t
      do concurrent(t=1:3*n)
         total(t) = field(t)
      end do
      do concurrent(t=1:n_task)
         call dipole_field_item(TRC_DC_INDEX(t), tile, damping, n, lmo, owner, dipole, total)
      end do
      do concurrent(t=1:n)
         call dipole_update_item(TRC_DC_INDEX(t), n, row, column, lmo, total, dipole, change)
      end do
   end subroutine induction_sweep

   pure subroutine dipole_field_item(t, tile, damping, n, lmo, owner, dipole, total)
      !! The field of a run of induced dipoles at one point
      !$acc routine seq
      integer, intent(in) :: t, tile, n
      real(dp), intent(in) :: damping
      real(dp), intent(in) :: lmo(N_OP, n), dipole(3, n)
      integer, intent(in) :: owner(n)
      real(dp), intent(inout) :: total(3, n)
      real(dp) :: f(3), r(3)
      real(dp) :: r2, inv2, inv3, along, damp
      integer :: i, j, c, first

      i = mod(t - 1, n) + 1
      first = ((t - 1)/n)*tile + 1
      f(1) = 0.0_dp
      f(2) = 0.0_dp
      f(3) = 0.0_dp
      do j = first, min(first + tile - 1, n)
         if (owner(j) == owner(i)) cycle
         r(1) = lmo(OP_X, i) - lmo(OP_X, j)
         r(2) = lmo(OP_X + 1, i) - lmo(OP_X + 1, j)
         r(3) = lmo(OP_X + 2, i) - lmo(OP_X + 2, j)
         r2 = r(1)*r(1) + r(2)*r(2) + r(3)*r(3)
         inv2 = 1.0_dp/r2
         damp = damping_factor(damping, r2)
         inv3 = inv2*sqrt(inv2)*damp
         along = 3.0_dp*(dipole(1, j)*r(1) + dipole(2, j)*r(2) + dipole(3, j)*r(3))*inv2
         do c = 1, 3
            f(c) = f(c) + (along*r(c) - dipole(c, j))*inv3
         end do
      end do
      do c = 1, 3
         !$acc atomic update
         total(c, i) = total(c, i) + f(c)
      end do
   end subroutine dipole_field_item

   pure subroutine dipole_update_item(i, n, row, column, lmo, total, dipole, change)
      !! mu = alpha F. The tensor of a localised orbital is not symmetric; its columns are the field's components.
      !$acc routine seq
      integer, intent(in) :: i, n, row, column
      real(dp), intent(in) :: lmo(N_OP, n), total(3, n)
      real(dp), intent(inout) :: dipole(3, n), change(3, n)
      real(dp) :: new
      integer :: c, at
      do c = 1, 3
         at = OP_POL + (c - 1)*row
         new = lmo(at, i)*total(1, i) + lmo(at + column, i)*total(2, i) + lmo(at + 2*column, i)*total(3, i)
         change(c, i) = new - dipole(c, i)
         dipole(c, i) = new
      end do
   end subroutine dipole_update_item

end module trc_efp_multipole
