module uccsd_test_support
   !!
   !! What the open-shell RI-CCSD(T) checks share (check_uccsd_ints): the three radicals of
   !! test/pyscf_refs/generate.py's gen_uccsd_ints and their reference files, a geometry reader
   !! that converts with CODATA 2018, the tight UHF, and the sign-invariant probes over the active
   !! orbitals of BOTH spins stacked, alpha then beta (the MO dipole matrices themselves come from
   !! rccsd_test_support's `mo_dipoles` on those stacked orbitals).
   !!
   !! A probe's `spaces` string names the space of each index: o, v the alpha active occupied and
   !! virtual orbitals, O, V the beta ones, so a mixed-spin block such as (ia|JB) is "ovOV".
   !!
   use pic_types, only: dp
   use trc_api, only: trc_basis_t, trc_pairlist_t
   use trc_scf_driver, only: trc_scf_options_t, trc_scf_result_t, trc_scf_run
   use trc_df_kernels, only: DF_LMAX, DF_LMAX_AUX
   use trc_constants, only: ANGSTROM_TO_BOHR
   use trc_basis_json, only: trc_basis_from_json
   use trc_error, only: error_t
   implicit none
   private
   public :: NUMOL, UMOL_LABEL, UMOL_XYZ, UMOL_REF, UMOL_SPIN, UMOL_NFROZEN, UMOL_PROBES
   public :: load_open_shell, run_uhf, uspace_block, uprobe2, uprobe4, fixed_t1

   integer, parameter :: NUMOL = 3
   character(len=16), parameter :: UMOL_LABEL(NUMOL) = [character(len=16) :: "nh2", "ho2 (Cs)", "o2 (triplet)"]
   character(len=16), parameter :: UMOL_XYZ(NUMOL) = [character(len=16) :: "nh2.xyz", "ho2.xyz", "o2.xyz"]
   character(len=24), parameter :: UMOL_REF(NUMOL) = [character(len=24) :: "uccsd_ints_nh2.ref", "uccsd_ints_ho2.ref", &
                                                      "uccsd_ints_o2.ref"]
   integer, parameter :: UMOL_SPIN(NUMOL) = [1, 1, 2]      !! nalpha - nbeta
   integer, parameter :: UMOL_NFROZEN(NUMOL) = [1, 2, 2]   !! frozen orbitals per spin
   logical, parameter :: UMOL_PROBES(NUMOL) = [.true., .true., .false.]
   !! O2's pi pairs are degenerate: its reference holds energies only (gen_uccsd_ints says why)

contains

   subroutine load_open_shell(im, bas, aux, pl, nalpha, nbeta, supported)
      !! Basis, RIFIT auxiliary basis and pair list of radical `im`, on the device. `supported` is false (and
      !! nothing is built) when this build's DF kernels stop below the cc-pVDZ-RIFIT shells.
      integer, intent(in) :: im
      type(trc_basis_t), intent(out) :: bas, aux
      type(trc_pairlist_t), intent(out) :: pl
      integer, intent(out) :: nalpha, nbeta
      logical, intent(out) :: supported

      real(dp), allocatable :: at_r(:, :)
      integer, allocatable :: zint(:)
      integer :: natm, nel
      type(error_t) :: err

      call read_xyz_hno(trim(UMOL_XYZ(im)), natm, zint, at_r)
      call trc_basis_from_json("basis_sets/cc-pvdz.json", natm, zint, at_r, bas, err)
      if (err%has_error()) error stop "uccsd_test_support: "//err%get_message()
      call trc_basis_from_json("basis_sets/cc-pvdz-rifit.json", natm, zint, at_r, aux, err)
      if (err%has_error()) error stop "uccsd_test_support: "//err%get_message()
      supported = maxval(bas%sh_l) <= DF_LMAX .and. maxval(aux%sh_l) <= DF_LMAX_AUX
      nel = sum(zint)
      nalpha = (nel + UMOL_SPIN(im))/2
      nbeta = (nel - UMOL_SPIN(im))/2
      if (.not. supported) return
      call bas%to_device()
      call aux%to_device()
      call pl%build(bas, 1.0e-12_dp)
      call pl%to_device()
   end subroutine load_open_shell

   subroutine run_uhf(bas, nalpha, nbeta, res)
      !! UHF to energy 1e-12 and commutator 1e-12, full Fock builds. The probes are first order in the orbital
      !! error, and HO2 has a soft orbital rotation that magnifies it: at a commutator of 1e-11 on both sides (the
      !! restricted checks' setting) HO2's probes differed from pyscf's by 1.1e-10 relative, so both sides go to
      !! 1e-12 (gen_uccsd_ints: pyscf's gradient). HO2 converges slowly (pyscf's DIIS took about 260 iterations),
      !! hence the cap of 400.
      type(trc_basis_t), intent(in) :: bas
      integer, intent(in) :: nalpha, nbeta
      type(trc_scf_result_t), intent(out) :: res

      type(trc_scf_options_t) :: opts

      opts = trc_scf_options_t()
      opts%unrestricted = .true.
      opts%conv_energy = 1.0e-12_dp
      opts%conv_density = 1.0e-12_dp
      opts%conv_diis = 1.0e-12_dp
      opts%incremental = .false.
      opts%max_iteration = 400
      call trc_scf_run(bas, nalpha, nbeta, opts, res)
   end subroutine run_uhf

   subroutine read_xyz_hno(path, natm, zint, at_r)
      !! H, N and O, converted with CODATA 2018 (see rccsd_test_support's reader for why not trc_test_basis's)
      character(len=*), intent(in) :: path
      integer, intent(out) :: natm
      integer, allocatable, intent(out) :: zint(:)
      real(dp), allocatable, intent(out) :: at_r(:, :)
      integer :: unit, i
      character(len=8) :: symbol
      character(len=256) :: line
      real(dp) :: xyz(3)

      open (newunit=unit, file=path, status="old", action="read")
      read (unit, *) natm
      read (unit, "(a)") line
      allocate (zint(natm), at_r(3, natm))
      do i = 1, natm
         read (unit, *) symbol, xyz
         select case (trim(symbol))
         case ("H"); zint(i) = 1
         case ("N"); zint(i) = 7
         case ("O"); zint(i) = 8
         case default; error stop "uccsd_test_support: only H, N and O are supported"
         end select
         at_r(:, i) = xyz*ANGSTROM_TO_BOHR
      end do
      close (unit)
   end subroutine read_xyz_hno

   subroutine space_range(c, noa, nacta, nob, ntot, r0, r1)
      !! The rows of the stacked active space that space `c` (o, v, O, V) covers
      character, intent(in) :: c
      integer, intent(in) :: noa, nacta, nob, ntot
      integer, intent(out) :: r0, r1

      select case (c)
      case ("o"); r0 = 1; r1 = noa
      case ("v"); r0 = noa + 1; r1 = nacta
      case ("O"); r0 = nacta + 1; r1 = nacta + nob
      case ("V"); r0 = nacta + nob + 1; r1 = ntot
      case default; error stop "uccsd_test_support: a space is one of o, v, O, V"
      end select
   end subroutine space_range

   function uspace_block(m, sa, sb, noa, nacta, nob) result(blk)
      !! m (over the stacked active space) restricted to the rows of space `sa` and the columns of `sb`
      real(dp), intent(in) :: m(:, :)
      character, intent(in) :: sa, sb
      integer, intent(in) :: noa, nacta, nob
      real(dp), allocatable :: blk(:, :)
      integer :: r0, r1, c0, c1

      call space_range(sa, noa, nacta, nob, size(m, 1), r0, r1)
      call space_range(sb, noa, nacta, nob, size(m, 2), c0, c1)
      allocate (blk(r1 - r0 + 1, c1 - c0 + 1))
      blk = m(r0:r1, c0:c1)
   end function uspace_block

   function uprobe2(a, spaces, dip, noa, nacta, nob) result(p)
      !! |A|, sum A_pq X_pq, sum A_pq (XY)_pq (the reference probes of a 2-index tensor)
      real(dp), intent(in) :: a(:, :)
      character(len=2), intent(in) :: spaces
      real(dp), intent(in) :: dip(:, :, :)
      integer, intent(in) :: noa, nacta, nob
      real(dp) :: p(3)

      real(dp), allocatable :: xpq(:, :), xy(:, :)

      xpq = uspace_block(dip(:, :, 1), spaces(1:1), spaces(2:2), noa, nacta, nob)
      xy = uspace_block(dip(:, :, 4), spaces(1:1), spaces(2:2), noa, nacta, nob)
      p(1) = sqrt(sum(a*a))
      p(2) = sum(a*xpq)
      p(3) = sum(a*xy)
   end function uprobe2

   function uprobe4(a, spaces, dip, noa, nacta, nob) result(p)
      !! |A|, sum A X_pq Y_rs, sum A X_pr Z_qs, sum A Y_ps Z_qr (the reference probes of a 4-index tensor)
      real(dp), intent(in) :: a(:, :, :, :)
      character(len=4), intent(in) :: spaces
      real(dp), intent(in) :: dip(:, :, :)
      integer, intent(in) :: noa, nacta, nob
      real(dp) :: p(4)

      real(dp), allocatable :: xpq(:, :), yrs(:, :), xpr(:, :), zqs(:, :), yps(:, :), zqr(:, :)
      integer :: i1, i2, i3, i4
      real(dp) :: v

      xpq = uspace_block(dip(:, :, 1), spaces(1:1), spaces(2:2), noa, nacta, nob)
      yrs = uspace_block(dip(:, :, 2), spaces(3:3), spaces(4:4), noa, nacta, nob)
      xpr = uspace_block(dip(:, :, 1), spaces(1:1), spaces(3:3), noa, nacta, nob)
      zqs = uspace_block(dip(:, :, 3), spaces(2:2), spaces(4:4), noa, nacta, nob)
      yps = uspace_block(dip(:, :, 2), spaces(1:1), spaces(4:4), noa, nacta, nob)
      zqr = uspace_block(dip(:, :, 3), spaces(2:2), spaces(3:3), noa, nacta, nob)
      p = 0.0_dp
      do i4 = 1, size(a, 4)
         do i3 = 1, size(a, 3)
            do i2 = 1, size(a, 2)
               do i1 = 1, size(a, 1)
                  v = a(i1, i2, i3, i4)
                  p(1) = p(1) + v*v
                  p(2) = p(2) + v*xpq(i1, i2)*yrs(i3, i4)
                  p(3) = p(3) + v*xpr(i1, i3)*zqs(i2, i4)
                  p(4) = p(4) + v*yps(i1, i4)*zqr(i2, i3)
               end do
            end do
         end do
      end do
      p(1) = sqrt(p(1))
   end function uprobe4

   subroutine fixed_t1(dip, c_o, c_v, eps_o, eps_v, t1)
      !! gen_uccsd_ints's fixed singles of one spin: t1(i,a) = (0.03 X + 0.02 Y + 0.01 Z)(i,a) / (e_i - e_a), the
      !! dipole rows `c_o` (that spin's occupied space) and columns `c_v` (its virtual space) of the stacked matrices
      real(dp), intent(in) :: dip(:, :, :)
      integer, intent(in) :: c_o, c_v   !! offsets: occupied row i is c_o + i, virtual column a is c_v + a
      real(dp), intent(in) :: eps_o(:), eps_v(:)
      real(dp), intent(out) :: t1(:, :)
      integer :: i, a

      do a = 1, size(eps_v)
         do i = 1, size(eps_o)
            t1(i, a) = (0.03_dp*dip(c_o + i, c_v + a, 1) + 0.02_dp*dip(c_o + i, c_v + a, 2) + &
                        0.01_dp*dip(c_o + i, c_v + a, 3))/(eps_o(i) - eps_v(a))
         end do
      end do
   end subroutine fixed_t1

end module uccsd_test_support
