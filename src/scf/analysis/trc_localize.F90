module trc_localize
   !! Foster-Boys localised orbitals of a closed-shell reference: the bonds and lone pairs a fragment potential is
   !! distributed over.
   !!
   !!     call trc_localize_boys(b, la, scf, nocc, opts, lmo)
   !!     if (lmo%err%has_error()) ...
   !!     ! lmo%u, lmo%coefficients, lmo%centroid, lmo%fock
   !!
   !! **What is optimised.** The valence occupied orbitals are rotated among themselves until the sum of squared
   !! centroids sum_i |<i|r|i>|^2 is stationary and a maximum for every pair, which minimises the total spread
   !! sum_i <i|r^2|i> - |<i|r|i>|^2. The core orbitals (`ncore`, lowest first) are left out, as GAMESS's MAKEFP and
   !! metalquicha do. A pair rotated by g changes the sum by a pure sinusoid in 4 g: with u = (r_ii - r_jj)/2 and
   !! v = r_ij, P = (|u|^2 - |v|^2)/2 and Q = u.v, the maximum is at g = atan2(Q, P)/4 and never lowers the sum.
   !!
   !! **How.** Serial Jacobi sweeps on the host, on three (nlmo, nlmo) dipole matrices and the rotation U; the AO
   !! coefficients are multiplied once, at the end. The dipole matrices come from the device. One call serves a whole
   !! potential.
   !!
   !! **Convergence.** Every pair's angle below `angle_tol`, or below what round-off in the dipole matrices lets one
   !! compute: a pair the sum does not depend on (two lone pairs around an axis) has no angle, and rotating it by noise
   !! would never end. Reaching `max_sweeps` is an error, not a result. The limit is high because the count is: sweeps are
   !! cheap once most pairs are still, and heavy lone pairs turn slowly about their axis (620 sweeps for CHFClN, 20 to
   !! 80 for first-row molecules).
   !!
   !! **Memory.** 72 (nao^2 + nao nlmo + nlmo^2) device bytes for the moments, 0.4 GB for 250 atoms in 6-31G(d)
   !! (nao = 2125) and 3.6 GB with nao = 6875; checked against the free memory.
   !!
   !! **Order and sign.** The sweeps leave both to the signs of the canonical orbitals, so they are fixed afterwards:
   !! ascending <i|F|i>, and among orbitals equal in that to ENERGY_TIE, ascending x, then y, then z of the centroid,
   !! each equal to POSITION_TIE before the next decides. The energy comes first because it does not change when the
   !! molecule is turned. The largest AO coefficient of each orbital is positive, the first one among equals. metalquicha
   !! and GAMESS keep the order of their own sweeps, so a comparison has to match orbitals by centroid.
   !!
   !! **Uniqueness.** A symmetric pi system has equivalent solutions (the Kekule structures of benzene) and which one
   !! comes out depends on round-off. Sums over orbitals and the spread are well defined there, single orbitals are not.
   use pic_types, only: dp, int64, int_index
   use pic_blas_interfaces, only: pic_gemm
   use pic_logger, only: global_logger
   use pic_sorting, only: sort_index
   use pic_strings, only: to_string
   use pic_timer, only: timer_type
   use trc_basis_types, only: trc_basis_t, trc_pairlist_t
   use trc_device_memory, only: device_memory_fits
   use trc_error, only: error_t, ERROR_GENERIC, ERROR_VALIDATION
   use trc_linalg, only: trc_linalg_t, trc_gemm_batch_t, trc_gemm_batch
   use trc_moments, only: trc_ao_moments_t, moments_lmax_refusal, N_SECOND_MOMENTS
   use trc_scf_settings, only: trc_scf_result_t
   use trc_step_table, only: step_table_t
   implicit none
   private

   public :: trc_localize_options_t, trc_lmo_t
   public :: trc_localize_boys, trc_localize_refusal, localize_boys_rotate, localize_core_orbitals, localize_order

   real(dp), parameter :: ENERGY_TIE = 1.0e-6_dp
      !! Hartree. Symmetry-equivalent orbitals agree to 1e-9 with a tightly converged SCF.
   real(dp), parameter :: POSITION_TIE = 1.0e-5_dp
      !! Bohr
   real(dp), parameter :: SIGN_TIE = 1.0e-6_dp
      !! Relative: coefficients this close to the largest count as equal to it.
   real(dp), parameter :: PAIR_THRESHOLD = 1.0e-14_dp
      !! Overlap bound under which a shell pair's moments are dropped.
   integer, parameter :: ST_INTEGRALS = 1, ST_SWEEPS = 2, ST_ORBITALS = 3, N_STEP = 3
   character(len=24), parameter :: STEP_NAMES(N_STEP) = [character(len=24) :: "dipole and r^2 integrals", &
                                                         "Jacobi sweeps (host)", "orbitals, Fock (host)"]

   type :: trc_localize_options_t
      integer :: ncore = -1
      !! Core orbitals left out, lowest first; -1 takes `localize_core_orbitals` of every atom.
      integer :: max_sweeps = 2000
      real(dp) :: angle_tol = 1.0e-13_dp
      !! Radians. On the angle, not on the functional: near the maximum the functional's error is the angle's squared.
      !! What is left to turn is many times the last angle, because slow pairs shrink it by little per sweep: at 1e-10
      !! formamide's centroids depended on the starting orbitals by 3e-9 Bohr, at 1e-13 by 4e-12, for a third more sweeps.
      logical :: verbose = .false.
      !! Log a summary and a table of the time per step.
   end type trc_localize_options_t

   type :: trc_lmo_t
      !! The localised orbitals. After an error the arrays are not allocated.
      type(error_t) :: err
      logical :: converged = .false.
      integer :: nocc = 0, ncore = 0, nlmo = 0
      !! nlmo = nocc - ncore
      real(dp), allocatable :: u(:, :)
      !! (nocc, nlmo) localised orbital j = sum_i u(i, j) canonical orbital i; the core rows are zero.
      real(dp), allocatable :: coefficients(:, :)
      !! (nao, nlmo) in the AO order of the basis.
      real(dp), allocatable :: centroid(:, :)
      !! (3, nlmo) <j|r|j>, bohr.
      real(dp), allocatable :: fock(:, :)
      !! (nlmo, nlmo) the Fock matrix between localised orbitals, hartree.
      real(dp), allocatable :: energy(:)
      !! (nocc) the canonical orbital energies, cores included.
      real(dp) :: spread = 0.0_dp
      !! The minimised functional, sum_j <j|r^2|j> - |<j|r|j>|^2, bohr^2. Independent of the origin.
      integer :: sweeps = 0
      real(dp) :: seconds = 0.0_dp
   end type trc_lmo_t

contains

   subroutine trc_localize_boys(b, la, scf, nocc, opts, lmo, ao_moments)
      !! Localise the valence orbitals of `scf`, the converged closed-shell SCF of `nocc` doubly occupied orbitals in
      !! the Cartesian basis `b` (on the device). `la` is initialised.
      type(trc_basis_t), intent(in) :: b
      type(trc_linalg_t), intent(inout) :: la
      type(trc_scf_result_t), intent(in) :: scf
      integer, intent(in) :: nocc
      type(trc_localize_options_t), intent(in) :: opts
      type(trc_lmo_t), intent(out) :: lmo
      type(trc_ao_moments_t), intent(in), optional :: ao_moments
      !! The moment matrices of `b`, already built about any point: the integrals are then not computed again.
      type(step_table_t) :: table
      type(timer_type) :: whole, clock
      real(dp), allocatable :: moments(:, :, :), u(:, :)
      real(dp) :: centre(3)
      character(len=:), allocatable :: reason

      call whole%start()
      reason = trc_localize_refusal(b, scf, nocc, opts, lmo%ncore)
      if (len(reason) > 0) then
         call lmo%err%set(ERROR_VALIDATION, "trc_localize: "//reason)
         return
      end if
      lmo%nocc = nocc
      lmo%nlmo = nocc - lmo%ncore
      ! The result does not depend on the origin; one inside the molecule keeps the most digits.
      centre = sum(b%at_r, dim=2)/b%natm
      if (present(ao_moments)) centre = ao_moments%origin
      if (.not. device_memory_fits(lmo%err, "trc_localize: the moment integrals", &
                                   8_int64*N_SECOND_MOMENTS*(int(b%nao, int64)*(b%nao + lmo%nlmo) + &
                                                             int(lmo%nlmo, int64)**2))) return
      call table%init("localize", STEP_NAMES)

      call table%step_on(la, ST_INTEGRALS, clock)
      allocate (moments(lmo%nlmo, lmo%nlmo, N_SECOND_MOMENTS), u(lmo%nlmo, lmo%nlmo))
      if (present(ao_moments)) then
         call transform_moments(la, b%nao, lmo%nlmo, scf%cmo(:, lmo%ncore + 1:nocc, 1), ao_moments%values, moments)
      else
         call orbital_moments(b, la, lmo%nlmo, scf%cmo(:, lmo%ncore + 1:nocc, 1), centre, moments)
      end if
      call table%step_off(la, ST_INTEGRALS, clock)

      call table%step_on(la, ST_SWEEPS, clock)
      call localize_boys_rotate(lmo%nlmo, opts, moments(:, :, 1:3), u, lmo%sweeps, lmo%converged)
      call table%step_off(la, ST_SWEEPS, clock)
      if (.not. lmo%converged) then
         call lmo%err%set(ERROR_GENERIC, "trc_localize: the Boys localisation of "//to_string(lmo%nlmo)// &
                          " orbitals is not converged after "//to_string(lmo%sweeps)//" sweeps (max_sweeps, or a dipole "// &
                          "matrix that is not finite)")
         return
      end if

      call table%step_on(la, ST_ORBITALS, clock)
      call finish_orbitals(scf, centre, moments, u, lmo)
      call table%step_off(la, ST_ORBITALS, clock)
      lmo%seconds = whole%get_elapsed_time()
      if (opts%verbose) then
         call global_logger%info("  localize: "//to_string(lmo%nlmo)//" valence orbitals ("//to_string(lmo%ncore)// &
                                 " core left out), "//to_string(lmo%sweeps)//" sweeps, spread "// &
                                 to_string(lmo%spread, "f16.8")//" bohr^2")
         call table%report(lmo%seconds, 0, 1)
      end if
   end subroutine trc_localize_boys

   subroutine localize_boys_rotate(n, opts, dipole, u, sweeps, converged)
      !! The rotation U that localises `n` orbitals with the dipole matrices `dipole`, by cyclic Jacobi sweeps from the
      !! identity. On return `dipole` is U^T dipole U. `converged` is false at the sweep limit, and when the
      !! matrices hold a NaN.
      integer, intent(in) :: n
      type(trc_localize_options_t), intent(in) :: opts
      real(dp), intent(inout) :: dipole(n, n, 3)
      real(dp), intent(out) :: u(n, n)
      integer, intent(out) :: sweeps
      logical, intent(out) :: converged
      real(dp), parameter :: NOISE = 64.0_dp*epsilon(1.0_dp)
      !! The dipole matrices' error relative to their largest element, with room for the rotations' own.
      real(dp) :: du(3), dv(3)
      real(dp) :: p, q, size_pq, angle, error_pq, cosine, sine
      logical :: rotated
      integer :: i, j, k

      u = 0.0_dp
      do i = 1, n
         u(i, i) = 1.0_dp
      end do
      sweeps = 0
      ! False for a NaN, which every comparison below would take for a pair with nothing to gain.
      converged = all(abs(dipole) <= huge(1.0_dp))
      if (.not. converged) return
      do sweeps = 1, opts%max_sweeps
         rotated = .false.
         do i = 1, n - 1
            do j = i + 1, n
               do k = 1, 3
                  du(k) = 0.5_dp*(dipole(i, i, k) - dipole(j, j, k))
                  dv(k) = dipole(i, j, k)
               end do
               p = 0.5_dp*(sum(du**2) - sum(dv**2))
               q = sum(du*dv)
               size_pq = hypot(p, q)
               error_pq = NOISE*max(maxval(abs(dipole(i, i, :))), maxval(abs(dipole(j, j, :))), 1.0_dp)*(norm2(du) + norm2(dv))
               if (size_pq <= error_pq) cycle
               angle = 0.25_dp*atan2(q, p)
               if (abs(angle) <= opts%angle_tol .or. 4.0_dp*abs(angle)*size_pq <= error_pq) cycle
               rotated = .true.
               cosine = cos(angle)
               sine = sin(angle)
               call rotate_columns(n, i, j, cosine, sine, u)
               do k = 1, 3
                  call rotate_columns(n, i, j, cosine, sine, dipole(:, :, k))
                  call rotate_rows(n, i, j, cosine, sine, dipole(:, :, k))
               end do
            end do
         end do
         if (.not. rotated) return
      end do
      sweeps = opts%max_sweeps
      converged = .false.
   end subroutine localize_boys_rotate

   pure subroutine rotate_columns(n, i, j, cosine, sine, a)
      !! i' = cos i + sin j, j' = -sin i + cos j
      integer, intent(in) :: n, i, j
      real(dp), intent(in) :: cosine, sine
      real(dp), intent(inout) :: a(n, n)
      real(dp) :: ai
      integer :: m
      do m = 1, n
         ai = a(m, i)
         a(m, i) = cosine*ai + sine*a(m, j)
         a(m, j) = -sine*ai + cosine*a(m, j)
      end do
   end subroutine rotate_columns

   pure subroutine rotate_rows(n, i, j, cosine, sine, a)
      !! `rotate_columns` on the transpose
      integer, intent(in) :: n, i, j
      real(dp), intent(in) :: cosine, sine
      real(dp), intent(inout) :: a(n, n)
      real(dp) :: ai
      integer :: m
      do m = 1, n
         ai = a(i, m)
         a(i, m) = cosine*ai + sine*a(j, m)
         a(j, m) = -sine*ai + cosine*a(j, m)
      end do
   end subroutine rotate_rows

   subroutine localize_order(energy, centroid, order)
      !! The module's order: `order(k)` is the old index of the k-th orbital. Orbitals are compared as groups whose
      !! neighbours are within the tolerance, so round-off cannot swap equivalent ones.
      real(dp), intent(in) :: energy(:), centroid(:, :)
      integer, intent(out) :: order(:)
      real(dp), allocatable :: key(:), part(:)
      integer(int_index), allocatable :: position(:)
      logical, allocatable :: starts(:)
      real(dp) :: tie
      integer :: n, i, k, first, last

      n = size(energy)
      order = [(i, i=1, n)]
      allocate (starts(n + 1))
      starts = .false.
      starts(1) = .true.
      starts(n + 1) = .true.
      do k = 0, 3
         if (k == 0) then
            key = energy
            tie = ENERGY_TIE
         else
            key = centroid(k, :)
            tie = POSITION_TIE
         end if
         first = 1
         do while (first <= n)
            last = first
            do while (.not. starts(last + 1))
               last = last + 1
            end do
            part = key(order(first:last))
            allocate (position(last - first + 1))
            call sort_index(part, position)
            order(first:last) = order(first - 1 + int(position))
            deallocate (position)
            do i = 2, last - first + 1
               if (part(i) - part(i - 1) > tie) starts(first + i - 1) = .true.
            end do
            first = last + 1
         end do
      end do
   end subroutine localize_order

   elemental integer function localize_core_orbitals(charge) result(ncore)
      !! Core orbitals of one atom with nuclear charge `charge`, by period, a ghost none. The set MAKEFP leaves out, and
      !! through xenon metalquicha's; the API's frozen core of the correlation methods counts the same.
      real(dp), intent(in) :: charge
      integer, parameter :: N_PERIOD = 5
      integer, parameter :: LAST_OF_PERIOD(N_PERIOD) = [2, 10, 18, 36, 54], CORE(0:N_PERIOD) = [0, 1, 5, 9, 18, 27]
      ncore = CORE(count(nint(charge) > LAST_OF_PERIOD))
   end function localize_core_orbitals

   subroutine orbital_moments(b, la, n, c, centre, mo)
      !! The first and second moments about `centre` between the orbitals `c` (host arrays)
      type(trc_basis_t), intent(in) :: b
      type(trc_linalg_t), intent(inout) :: la
      integer, intent(in) :: n
      real(dp), intent(in) :: c(b%nao, n), centre(3)
      real(dp), intent(out) :: mo(n, n, N_SECOND_MOMENTS)
      type(trc_pairlist_t) :: pairs
      type(trc_ao_moments_t) :: ao
      call pairs%build(b, PAIR_THRESHOLD)
      call pairs%to_device()
      call ao%build(b, pairs, centre)
      call transform_moments(la, b%nao, n, c, ao%values, mo)
      call ao%release()
      call pairs%release()
   end subroutine orbital_moments

   subroutine transform_moments(la, nao, n, c, ao, mo)
      !! mo = C^T ao C for the nine matrices `ao`, which are on the device. `c` and `mo` are host arrays; a `c` that is on
      !! the device already is used there.
      type(trc_linalg_t), intent(inout) :: la
      integer, intent(in) :: nao, n
      real(dp), intent(in) :: c(nao, n), ao(nao, nao, N_SECOND_MOMENTS)
      real(dp), intent(out) :: mo(n, n, N_SECOND_MOMENTS)
      type(trc_gemm_batch_t) :: gb
      real(dp), allocatable :: half(:, :, :)
      integer(int64) :: nao8, n8
      nao8 = nao
      n8 = n
      allocate (half(nao, n, N_SECOND_MOMENTS))
      !$acc enter data copyin(c) create(half, mo)
      gb = trc_gemm_batch(nao, n, nao, N_SECOND_MOMENTS, lda=nao, ldb=nao, ldc=nao, &
                          sa=nao8*nao8, sb=0_int64, sc=nao8*n8)
      call la%gemm_batched(gb, ao, c, half)
      gb = trc_gemm_batch(n, n, nao, N_SECOND_MOMENTS, lda=nao, ldb=nao, ldc=n, &
                          sa=0_int64, sb=nao8*n8, sc=n8*n8, transa="T")
      call la%gemm_batched(gb, c, half, mo)
      call la%sync()
      !$acc update self(mo)
      !$acc exit data delete(c, half, mo)
      deallocate (half)
   end subroutine transform_moments

   subroutine finish_orbitals(scf, centre, moments, u, lmo)
      !! Order, signs and everything derived from U. `moments(:, :, 1:3)` are the rotated dipoles, the others canonical.
      type(trc_scf_result_t), intent(in) :: scf
      real(dp), intent(in) :: centre(3)
      real(dp), intent(in) :: moments(:, :, :), u(:, :)
      type(trc_lmo_t), intent(inout) :: lmo
      real(dp), allocatable :: energy(:), centroid(:, :), scaled(:, :)
      integer, allocatable :: order(:)
      real(dp) :: largest
      integer :: n, i, j, k, nc

      n = lmo%nlmo
      nc = lmo%ncore
      allocate (energy(n), centroid(3, n), order(n))
      lmo%spread = 0.0_dp
      do j = 1, n
         energy(j) = sum(u(:, j)**2*scf%eps(nc + 1:lmo%nocc, 1))
         do k = 1, 3
            centroid(k, j) = moments(j, j, k)
         end do
         ! The trace of r^2 does not change under the rotation.
         lmo%spread = lmo%spread + moments(j, j, 4) + moments(j, j, 5) + moments(j, j, 6) - sum(centroid(:, j)**2)
         centroid(:, j) = centroid(:, j) + centre
      end do
      call localize_order(energy, centroid, order)

      allocate (lmo%u(lmo%nocc, n), lmo%coefficients(size(scf%cmo, 1), n), lmo%centroid(3, n), lmo%fock(n, n))
      lmo%u = 0.0_dp
      lmo%u(nc + 1:, :) = u(:, order)
      lmo%centroid = centroid(:, order)
      call pic_gemm(scf%cmo(:, 1:lmo%nocc, 1), lmo%u, lmo%coefficients)
      do j = 1, n
         largest = maxval(abs(lmo%coefficients(:, j)))
         do i = 1, size(lmo%coefficients, 1)
            if (abs(lmo%coefficients(i, j)) >= (1.0_dp - SIGN_TIE)*largest) exit
         end do
         if (lmo%coefficients(i, j) < 0.0_dp) then
            lmo%coefficients(:, j) = -lmo%coefficients(:, j)
            lmo%u(:, j) = -lmo%u(:, j)
         end if
      end do
      lmo%energy = scf%eps(1:lmo%nocc, 1)
      allocate (scaled(lmo%nocc, n))
      do j = 1, n
         scaled(:, j) = lmo%energy*lmo%u(:, j)
      end do
      call pic_gemm(lmo%u, scaled, lmo%fock, transa="T")
   end subroutine finish_orbitals

   function trc_localize_refusal(b, scf, nocc, opts, ncore) result(msg)
      !! Why this reference cannot be localised, or an empty string; `ncore` is the core count to use. Costs nothing: a
      !! caller with other work to do first asks here.
      type(trc_basis_t), intent(in) :: b
      type(trc_scf_result_t), intent(in) :: scf
      integer, intent(in) :: nocc
      type(trc_localize_options_t), intent(in) :: opts
      integer, intent(out) :: ncore
      character(len=:), allocatable :: msg

      ncore = opts%ncore
      if (ncore < 0) ncore = sum(localize_core_orbitals(b%at_z))
      msg = moments_lmax_refusal(b)
      if (len(msg) > 0) return
      if (scf%nspin /= 1) then
         msg = "needs a restricted closed-shell reference"
      else if (.not. scf%converged) then
         msg = "the SCF did not converge"
      else if (b%spherical) then
         msg = "needs a Cartesian basis (load it with force_cart)"
      else if (size(scf%cmo, 1) /= b%nao .or. nocc > size(scf%cmo, 2) .or. nocc < 1) then
         msg = "the reference's orbitals ("//to_string(size(scf%cmo, 1))//" x "//to_string(size(scf%cmo, 2))// &
               ") do not hold "//to_string(nocc)//" occupied orbitals of "//to_string(b%nao)//" functions"
      else if (opts%ncore < 0 .and. any(abs(b%at_z) > 0.0_dp .and. abs(b%at_z - real(b%at_elem, dp)) > 0.0_dp)) then
         msg = "the core orbitals left by an effective core potential (or an altered nuclear charge) are not known: "// &
               "give ncore"
      else if (ncore >= nocc) then
         msg = "no valence orbital is left: "//to_string(ncore)//" core of "//to_string(nocc)//" occupied"
      else if (.not. (opts%angle_tol > 0.0_dp)) then
         msg = "angle_tol must be positive"
      end if
   end function trc_localize_refusal

end module trc_localize
