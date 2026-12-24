module trc_nmr_isotopes
   !!
   !! The isotope an NMR experiment observes for each element and its nuclear g factor (H through Cl), and the
   !! conversions of a reduced spin-spin coupling. A coupling in hertz belongs to a pair of isotopes, the reduced
   !! one to a pair of elements. Carbon is 13C, not the abundant and spinless 12C. The table is metalquicha's, so
   !! that both programs quote a coupling for the same nuclei.
   !!
   use pic_types, only: dp
   use trc_constants, only: HARTREE_TO_J, H_SI
   implicit none
   private

   public :: nmr_isotopes_lookup, nmr_isotopes_hertz, nmr_isotopes_si

   integer, parameter :: N_TABLE = 17
   integer, parameter :: MASS_NUMBER(N_TABLE) = [1, 3, 7, 9, 11, 13, 15, 17, 19, 21, 23, 25, 27, 29, 31, 33, 35]
   real(dp), parameter :: G_FACTOR(N_TABLE) = [ &
                          5.5856946893_dp, -4.255250615_dp, 2.170951_dp, -0.784993_dp, 1.792433_dp, 1.4048236_dp, &
                          -0.56637768_dp, -0.757516_dp, 5.257736_dp, -0.441198_dp, 1.478348_dp, -0.34218_dp, &
                          1.4566028_dp, -1.11058_dp, 2.26320_dp, 0.429214_dp, 0.5479162_dp]
   !! The magnetic moment in nuclear magnetons over the spin.
   real(dp), parameter :: PROTON_ELECTRON_MASS_RATIO = 1836.15267343_dp   !! CODATA 2018
   real(dp), parameter :: MU_N_AU = 0.5_dp/PROTON_ELECTRON_MASS_RATIO
   !! The nuclear magneton, atomic units.
   real(dp), parameter :: MU_N_SI = 5.0507837461e-27_dp
   !! The same in J/T, CODATA 2018.

contains

   elemental subroutine nmr_isotopes_lookup(z, mass, g)
      !! Mass number and g factor of the observed isotope of element `z`; both zero beyond the table, whose
      !! couplings exist in reduced form only.
      integer, intent(in) :: z
      integer, intent(out) :: mass
      real(dp), intent(out) :: g
      mass = 0
      g = 0.0_dp
      if (z < 1 .or. z > N_TABLE) return
      mass = MASS_NUMBER(z)
      g = G_FACTOR(z)
   end subroutine nmr_isotopes_lookup

   elemental real(dp) function nmr_isotopes_hertz(k, ga, gb) result(j)
      !! J in Hz from the reduced coupling `k` (atomic units) and the two g factors.
      real(dp), intent(in) :: k, ga, gb
      j = HARTREE_TO_J/H_SI*MU_N_AU**2*ga*gb*k
   end function nmr_isotopes_hertz

   elemental real(dp) function nmr_isotopes_si(k) result(ksi)
      !! The reduced coupling in 10^19 T^2/J, the unit the literature tabulates.
      real(dp), intent(in) :: k
      ksi = HARTREE_TO_J*MU_N_AU**2*k/MU_N_SI**2*1.0e-19_dp
   end function nmr_isotopes_si

end module trc_nmr_isotopes
