module trc_vib_intensities
   !!
   !! Infrared intensities and Raman activities of the harmonic normal modes: the nuclear
   !! derivatives of the dipole and of the polarizability (trc_field_derivatives) projected on
   !! `trc_vibrational_analysis`'s displacement vectors. Host only, and independent of how either
   !! was made: any Hessian's modes, any derivatives in the same order.
   !!
   !! With d/dQ_n = sum_j (L_jn / sqrt(m_j)) d/dx_j, Q in sqrt(amu) bohr:
   !!   A_n = (pi N_A / 3 c^2) (e^2/4 pi eps0) |d mu/dQ_n|^2, km/mol, the integrated band intensity;
   !!   S_n = 45 a'^2 + 7 g'^2, A^4/amu, from the mean a' = Tr(alpha')/3 and the anisotropy
   !!         g'^2 = ((xx-yy)^2 + (yy-zz)^2 + (zz-xx)^2)/2 + 3 (xy^2 + xz^2 + yz^2);
   !!   rho_n = 3 g'^2 / (45 a'^2 + 4 g'^2), the depolarisation ratio for plane-polarised light,
   !!         between 0 and 3/4 (0 for a mode without Raman activity).
   !! Within a degenerate set only the sums over the set are unique.
   use pic_types, only: dp
   use pic_logger, only: global_logger
   use pic_strings, only: to_string
   use trc_constants, only: PI, NA_SI, C_SI, HARTREE_TO_J, AMU_TO_KG, BOHR_TO_ANGSTROM
   use trc_error, only: error_t, ERROR_VALIDATION
   implicit none
   private

   public :: trc_vib_ir_intensities, trc_vib_raman_activities, trc_vib_intensity_log_table
   public :: IR_AU_TO_KM_MOL

   real(dp), parameter :: IR_AU_TO_KM_MOL = PI*NA_SI/(3.0_dp*C_SI**2)*HARTREE_TO_J*(BOHR_TO_ANGSTROM*1.0e-10_dp)/AMU_TO_KG &
                                            *1.0e-3_dp
      !! (e^2/amu) to km/mol: e^2/(4 pi eps0) is E_h a_0. Evaluates to 974.88.
   real(dp), parameter :: ACTIVITY_FLOOR = 1.0e-20_dp
      !! Below this (bohr^4/amu) a mode has no Raman activity and no depolarisation ratio.

contains

   subroutine project(deriv, displacement, along, error)
      !! along(:, n) = d(property)/dQ_n from deriv (ncomp, 3 natm) and displacement (3, natm, nmode).
      real(dp), intent(in) :: deriv(:, :)
      real(dp), intent(in) :: displacement(:, :, :)
      real(dp), allocatable, intent(out) :: along(:, :)
      type(error_t), intent(inout) :: error
      integer :: n, a, c

      if (size(displacement, 1) /= 3 .or. size(deriv, 2) /= 3*size(displacement, 2)) then
         call error%set(ERROR_VALIDATION, "vibrational intensities: the derivatives are of "//to_string(size(deriv, 2))// &
                        " coordinates, the modes of "//to_string(size(displacement, 1)*size(displacement, 2)))
         return
      end if
      allocate (along(size(deriv, 1), size(displacement, 3)))
      along = 0.0_dp
      do n = 1, size(displacement, 3)
         do a = 1, size(displacement, 2)
            do c = 1, 3
               along(:, n) = along(:, n) + deriv(:, 3*(a - 1) + c)*displacement(c, a, n)
            end do
         end do
      end do
   end subroutine project

   subroutine trc_vib_ir_intensities(dmu, displacement, intensity, error)
      !! intensity(n), km/mol, from dmu (3, 3 natm), atomic units.
      real(dp), intent(in) :: dmu(:, :)
      real(dp), intent(in) :: displacement(:, :, :)
      real(dp), allocatable, intent(out) :: intensity(:)
      type(error_t), intent(inout) :: error
      real(dp), allocatable :: along(:, :)

      if (size(dmu, 1) /= 3) then
         call error%set(ERROR_VALIDATION, "vibrational intensities: the dipole derivatives must have 3 components")
         return
      end if
      call project(dmu, displacement, along, error)
      if (error%has_error()) return
      intensity = IR_AU_TO_KM_MOL*sum(along**2, dim=1)
   end subroutine trc_vib_ir_intensities

   subroutine trc_vib_raman_activities(dalpha, displacement, activity, depolarization, error)
      !! activity(n), A^4/amu, and depolarization(n) from dalpha (6, 3 natm), bohr^2, packed
      !! xx, yy, zz, xy, xz, yz.
      real(dp), intent(in) :: dalpha(:, :)
      real(dp), intent(in) :: displacement(:, :, :)
      real(dp), allocatable, intent(out) :: activity(:), depolarization(:)
      type(error_t), intent(inout) :: error
      real(dp), allocatable :: along(:, :)
      real(dp) :: mean2, aniso2
      integer :: n

      if (size(dalpha, 1) /= 6) then
         call error%set(ERROR_VALIDATION, "vibrational intensities: the polarizability derivatives must have 6 components")
         return
      end if
      call project(dalpha, displacement, along, error)
      if (error%has_error()) return
      allocate (activity(size(along, 2)), depolarization(size(along, 2)))
      do n = 1, size(along, 2)
         associate (d => along(:, n))
            mean2 = ((d(1) + d(2) + d(3))/3.0_dp)**2
            aniso2 = 0.5_dp*((d(1) - d(2))**2 + (d(2) - d(3))**2 + (d(3) - d(1))**2) &
                     + 3.0_dp*(d(4)**2 + d(5)**2 + d(6)**2)
         end associate
         activity(n) = (45.0_dp*mean2 + 7.0_dp*aniso2)*BOHR_TO_ANGSTROM**4
         depolarization(n) = 0.0_dp
         if (45.0_dp*mean2 + 4.0_dp*aniso2 > ACTIVITY_FLOOR) then
            depolarization(n) = 3.0_dp*aniso2/(45.0_dp*mean2 + 4.0_dp*aniso2)
         end if
      end do
   end subroutine trc_vib_raman_activities

   subroutine trc_vib_intensity_log_table(freq_cm1, intensity, activity, depolarization)
      !! One line per mode; the Raman columns only when both arrays are given. An imaginary mode has
      !! an "i" after its wavenumber, as in trc_vib_log_table.
      real(dp), intent(in) :: freq_cm1(:)
      real(dp), intent(in) :: intensity(:)
      real(dp), intent(in), optional :: activity(:), depolarization(:)
      character(len=128) :: line
      logical :: raman
      integer :: k

      raman = present(activity) .and. present(depolarization)
      line = "  mode   freq/cm-1    IR/(km/mol)"
      if (raman) line = trim(line)//"   Raman/(A^4/amu)   depolarisation"
      call global_logger%info(trim(line))
      do k = 1, size(freq_cm1)
         write (line, "(2x,i4,4x,f10.2,a,2x,f12.4)") k, abs(freq_cm1(k)), merge("i", " ", freq_cm1(k) < 0.0_dp), intensity(k)
         if (raman) write (line(36:), "(6x,f12.4,8x,f8.4)") activity(k), depolarization(k)
         call global_logger%info(trim(line))
      end do
   end subroutine trc_vib_intensity_log_table

end module trc_vib_intensities
