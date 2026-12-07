module uccsd_ref_energies
   !!
   !! The converged-energy records of test/pyscf_refs/uccsd_ints_*.ref (generate.py's gen_uccsd_ints: pyscf's
   !! DF-UCCSD(T) on a UHF reference, cc-pVDZ / cc-pVDZ-RIFIT), for the checks that drive the open-shell RI-CCSD(T)
   !! through the C ABI and the CLI (check_capi_uccsd, check_cli_uccsd), and the geometry of the radicals in Bohr with
   !! CODATA 2018, the conversion the library and the reference use. The records are found by tag from the start of
   !! the file (the probes of the integral-level checks sit between them and are not read). Kept apart from
   !! uccsd_test_support, which is on the references' hashed `files:` line, so that neither check restales them.
   !!
   use pic_types, only: dp
   use trc_constants, only: ANGSTROM_TO_BOHR
   use pyscf_ref_io, only: ref_require, ref_close
   implicit none
   private
   public :: uccsd_refs_t, read_uccsd_refs, read_radical_xyz

   type :: uccsd_refs_t
      !! pyscf's DF-UCCSD(T) of one radical, converged to 1e-12 (energy)
      integer :: noa = 0, nob = 0, nva = 0, nvb = 0, naux = 0
      integer :: nfrozen = 0             !! frozen orbitals per spin
      real(dp) :: e_scf = 0.0_dp         !! UHF total energy
      real(dp) :: e_mp2_aa = 0.0_dp      !! the UMP2 correlation parts
      real(dp) :: e_mp2_bb = 0.0_dp
      real(dp) :: e_mp2_ab = 0.0_dp
      real(dp) :: e_ccsd_corr = 0.0_dp   !! DF-UCCSD correlation energy
      real(dp) :: e_t = 0.0_dp           !! the (T) correction at the converged amplitudes
      real(dp) :: e_ccsd_t = 0.0_dp      !! the CCSD(T) TOTAL energy
   end type uccsd_refs_t

contains

   subroutine read_uccsd_refs(name, refs)
      !! Reads `pyscf_refs/<name>`; a missing file or tag stops the program (run generate.py)
      character(len=*), intent(in) :: name
      type(uccsd_refs_t), intent(out) :: refs
      integer :: u

      call ref_require(name, u)
      refs%noa = nint(seek(u, "NOA"))
      refs%nob = nint(seek(u, "NOB"))
      refs%nva = nint(seek(u, "NVA"))
      refs%nvb = nint(seek(u, "NVB"))
      refs%naux = nint(seek(u, "NAUX"))
      refs%nfrozen = nint(seek(u, "NFROZEN"))
      refs%e_scf = seek(u, "E_SCF")
      refs%e_mp2_aa = seek(u, "E_MP2_AA")
      refs%e_mp2_bb = seek(u, "E_MP2_BB")
      refs%e_mp2_ab = seek(u, "E_MP2_AB")
      refs%e_ccsd_corr = seek(u, "E_CCSD_CORR")
      refs%e_t = seek(u, "E_T")
      refs%e_ccsd_t = seek(u, "E_CCSD_T")
      call ref_close(u)
   end subroutine read_uccsd_refs

   function seek(u, tag) result(x)
      !! The number on the line of `tag`, searched from the start of the open file
      integer, intent(in) :: u
      character(len=*), intent(in) :: tag
      real(dp) :: x
      character(len=512) :: line
      integer :: stat, n

      rewind (u)
      n = len(tag)
      do
         read (u, "(a)", iostat=stat) line
         if (stat /= 0) error stop "uccsd_ref_energies: tag "//tag//" not in the reference"
         if (line(1:n + 1) == tag//" ") exit
      end do
      read (line(n + 2:), *) x
   end function seek

   subroutine read_radical_xyz(path, natm, charges, coords)
      !! An xyz file of H, N and O atoms: the nuclear charges and the coordinates in Bohr (3 natm, atom by atom)
      character(len=*), intent(in) :: path
      integer, intent(out) :: natm
      real(dp), allocatable, intent(out) :: charges(:), coords(:)
      integer :: unit, i
      character(len=8) :: symbol
      character(len=256) :: line
      real(dp) :: xyz(3)

      open (newunit=unit, file=path, status="old", action="read")
      read (unit, *) natm
      read (unit, "(a)") line
      allocate (charges(natm), coords(3*natm))
      do i = 1, natm
         read (unit, *) symbol, xyz
         select case (trim(symbol))
         case ("H"); charges(i) = 1.0_dp
         case ("N"); charges(i) = 7.0_dp
         case ("O"); charges(i) = 8.0_dp
         case default; error stop "uccsd_ref_energies: only H, N and O are supported"
         end select
         coords(3*i - 2:3*i) = xyz*ANGSTROM_TO_BOHR
      end do
      close (unit)
   end subroutine read_radical_xyz

end module uccsd_ref_energies
