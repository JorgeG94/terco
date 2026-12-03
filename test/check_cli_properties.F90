module check_cli_properties_suite
   !!
   !! The ground-state dipole moment and the unrestricted <S^2> in the CLI's --json: "dipole moment" (vector,
   !! magnitude, units) for every converged run, "s squared" and "spin multiplicity" for UHF and UKS only.
   !!
   !! References are test/pyscf_refs/scf_props.ref, all from pyscf (`dip_moment(unit='AU')` and `spin_square`, on a
   !! tightly converged SCF of the same geometry and basis): water RHF in spherical cc-pVDZ and in Cartesian 6-31G*,
   !! formamide B3LYP, the charged acetate (a dipole that depends on the origin, which is zero in both codes), HI with
   !! def2-SVP's ECP (the nuclear term uses the valence charge 25 on iodine, not 53), the NH2 doublet in UHF and UKS and
   !! the allyl radical, whose UHF determinant is spin contaminated (<S^2> = 0.97, 2S + 1 = 2.21). A charged, rotated
   !! and shifted formate checks the frames against terco itself: --symmetry on against C1, and a named group against
   !! a C1 run on the standard-frame geometry its JSON reports (dropping the frame shift from the nuclei fails both).
   !!
   !! Tolerances: the CLI runs at --econv 1e-11 --gconv 1e-9, and pyscf's references are converged to 1e-8 in the
   !! gradient. Measured against them, the energies agree to 1.2e-11 at worst (formamide B3LYP), the dipole components
   !! to 8.4e-9 (HI with its ECP; 0.3e-9 to 5.5e-9 elsewhere) and <S^2> and 2S + 1 to 7.7e-9 (allyl), the first-order
   !! effect of those convergence residuals. The bounds are 1e-7: a dozen times the worst, and far below the 0.02 a.u.
   !! or more by which every reference component that matters moves when the electronic term changes sign or the nuclear
   !! term is dropped (the negative control: both were made in the source and this check failed, see the commit).
   !!
   !! A test-drive suite. Arguments: the terco executable and a scratch directory.
   !!
   use pic_types, only: dp
   use pic_strings, only: to_string
   use json_module, only: json_file
   use testdrive, only: new_unittest, unittest_type, error_type, test_failed, check
   use pyscf_ref_io, only: ref_require, ref_close, ref_read_int, ref_read_real, ref_read_str, ref_read_vector
   implicit none
   private
   public :: collect_cli_properties, cli_exe, work_dir

   character(len=:), allocatable :: cli_exe
      !! The terco CLI binary, from the command line.
   character(len=:), allocatable :: work_dir
      !! A scratch directory this check owns.
   real(dp), parameter :: TOL_DIPOLE = 1.0e-7_dp
      !! Dipole components, a.u.
   real(dp), parameter :: TOL_ENERGY = 1.0e-8_dp
      !! Both codes must be in the same state before the properties are compared.
   real(dp), parameter :: TOL_S2 = 1.0e-7_dp
   integer, parameter :: FIRST_OPEN_SHELL = 6
      !! The cases from this one on carry <S^2> and 2S + 1.
   character(len=*), parameter :: CONV = ' --econv 1e-11 --gconv 1e-9 --iterations 200'

contains

   subroutine collect_cli_properties(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("water RHF, spherical cc-pVDZ", test_water_sph), &
                  new_unittest("water RHF, Cartesian 6-31G*", test_water_cart), &
                  new_unittest("formamide B3LYP", test_formamide_dft), &
                  new_unittest("acetate anion: the origin is zero", test_acetate), &
                  new_unittest("HI with an ECP: the valence charge on iodine", test_hi_ecp), &
                  new_unittest("NH2 UHF: dipole and <S^2>", test_nh2_uhf), &
                  new_unittest("NH2 UKS B3LYP: dipole and <S^2>", test_nh2_uks), &
                  new_unittest("allyl UHF: spin contamination", test_allyl), &
                  new_unittest("a restricted run has no spin keys; magnitude and units", test_keys), &
                  new_unittest("PCM and --symmetry runs report a dipole", test_pcm_symmetry), &
                  new_unittest("charged, off-origin formate: --symmetry on/off and a named group's frame", test_frames) &
                  ]
   end subroutine collect_cli_properties

   subroutine test_water_sph(error)
      type(error_type), allocatable, intent(out) :: error
      call compare_case(error, 1, 'water.xyz -b basis_sets/cc-pvdz.json', .false.)
   end subroutine test_water_sph

   subroutine test_water_cart(error)
      type(error_type), allocatable, intent(out) :: error
      call compare_case(error, 2, 'water.xyz -b basis_sets/6-31gs.json --cart', .false.)
   end subroutine test_water_cart

   subroutine test_formamide_dft(error)
      type(error_type), allocatable, intent(out) :: error
      call compare_case(error, 3, 'formamide.xyz -b basis_sets/def2-svp.json --func b3lyp', .false.)
   end subroutine test_formamide_dft

   subroutine test_acetate(error)
      type(error_type), allocatable, intent(out) :: error
      call compare_case(error, 4, 'acetate.xyz -b basis_sets/def2-svp.json --chrg -1', .false.)
   end subroutine test_acetate

   subroutine test_hi_ecp(error)
      type(error_type), allocatable, intent(out) :: error
      call compare_case(error, 5, 'hi.xyz -b basis_sets/def2-svp.json', .false.)
   end subroutine test_hi_ecp

   subroutine test_nh2_uhf(error)
      type(error_type), allocatable, intent(out) :: error
      call compare_case(error, 6, 'nh2.xyz -b basis_sets/cc-pvdz.json --uhf 1', .true.)
   end subroutine test_nh2_uhf

   subroutine test_nh2_uks(error)
      type(error_type), allocatable, intent(out) :: error
      call compare_case(error, 7, 'nh2.xyz -b basis_sets/cc-pvdz.json --uhf 1 --func b3lyp', .true.)
   end subroutine test_nh2_uks

   subroutine test_allyl(error)
      type(error_type), allocatable, intent(out) :: error
      call compare_case(error, 8, 'allyl.xyz -b basis_sets/6-31gs.json --cart --uhf 1', .true.)
   end subroutine test_allyl

   subroutine compare_case(error, icase, args, open_shell)
      !! Case `icase` of scf_props.ref against a CLI run with `args`: the energy (same state), the dipole vector and
      !! its magnitude and, for an open-shell case, <S^2> and the multiplicity.
      type(error_type), allocatable, intent(out) :: error
      integer, intent(in) :: icase
      character(len=*), intent(in) :: args
      logical, intent(in) :: open_shell
      type(json_file) :: json
      real(dp) :: mu_ref(3), mu(3), e_ref, s2_ref, mult_ref
      real(dp), allocatable :: vec(:)
      character(len=:), allocatable :: name
      integer :: rc
      logical :: found
      call read_case(icase, name, e_ref, mu_ref, s2_ref, mult_ref, open_shell)
      call terco(args//CONV, 'case'//to_string(icase), rc)
      call check(error, rc == 0, name//": the run failed, exit status "//to_string(rc))
      if (allocated(error)) return
      call load('case'//to_string(icase), json, error)
      if (allocated(error)) return
      call check(error, abs(get_real(json, 'scf energy') - e_ref) < TOL_ENERGY, name//": the scf energy is not pyscf's: "// &
                 to_string(get_real(json, 'scf energy') - e_ref))
      if (allocated(error)) return
      call json%get('dipole moment.vector', vec, found)
      call check(error, found .and. size(vec) == 3, name//": no dipole vector")
      if (allocated(error)) return
      mu = vec
      call check(error, all(abs(mu - mu_ref) < TOL_DIPOLE), name//": the dipole differs from pyscf's by "// &
                 to_string(maxval(abs(mu - mu_ref)))//", terco "//to_string(mu(1))//" "//to_string(mu(2))//" "// &
                 to_string(mu(3))//", pyscf "//to_string(mu_ref(1))//" "//to_string(mu_ref(2))//" "//to_string(mu_ref(3)))
      if (allocated(error)) return
      call check(error, abs(get_real(json, 'dipole moment.magnitude') - norm2(mu_ref)) < TOL_DIPOLE, &
                 name//": the magnitude is not the length of pyscf's vector")
      if (allocated(error)) return
      if (open_shell) then
         call check(error, abs(get_real(json, 's squared') - s2_ref) < TOL_S2, name//": <S^2> differs from pyscf's by "// &
                    to_string(get_real(json, 's squared') - s2_ref))
         if (allocated(error)) return
         call check(error, abs(get_real(json, 'spin multiplicity') - mult_ref) < TOL_S2, &
                    name//": 2S+1 differs from pyscf's by "//to_string(get_real(json, 'spin multiplicity') - mult_ref))
      end if
      call json%destroy()
   end subroutine compare_case

   subroutine test_keys(error)
      type(error_type), allocatable, intent(out) :: error
      type(json_file) :: json
      real(dp), allocatable :: vec(:)
      character(len=:), allocatable :: text
      integer :: rc
      logical :: found
      call terco('water.xyz -b basis_sets/6-31g.json'//CONV, 'keys', rc)
      call check(error, rc == 0, "the run failed, exit status "//to_string(rc))
      if (allocated(error)) return
      call load('keys', json, error)
      if (allocated(error)) return
      text = slurp(work_dir//'/keys.json')
      call check(error, index(text, '"dipole moment"') > 0, "no dipole moment")
      if (allocated(error)) return
      call check(error, index(text, '"s squared"') == 0 .and. index(text, '"spin multiplicity"') == 0, &
                 "a restricted run wrote spin keys")
      if (allocated(error)) return
      call check(error, get_text(json, 'dipole moment.units') == 'au', "the units are not au")
      if (allocated(error)) return
      call json%get('dipole moment.vector', vec, found)
      call check(error, found .and. size(vec) == 3, "no dipole vector")
      if (allocated(error)) return
      call check(error, abs(get_real(json, 'dipole moment.magnitude') - norm2(vec)) < 1.0e-14_dp, &
                 "the magnitude is not the length of the vector")
      if (allocated(error)) return
      ! water on the z axis (and in the molecular plane): the symmetry-forbidden components vanish
      call check(error, abs(vec(1)) < 1.0e-8_dp .and. abs(vec(2)) < 1.0e-8_dp .and. abs(vec(3)) > 0.3_dp, &
                 "water's dipole is not along z")
      call json%destroy()
   end subroutine test_keys

   subroutine test_pcm_symmetry(error)
      !! A PCM run keeps the polarised solute's dipole (larger than the gas phase), and a run held in a standard frame
      !! by --symmetry reports the dipole in the input frame: the same vector as the C1 run.
      type(error_type), allocatable, intent(out) :: error
      type(json_file) :: json
      real(dp) :: gas(3), pcm(3), sym(3)
      real(dp), allocatable :: vec(:)
      integer :: rc
      logical :: found
      call terco('water_rot.xyz -b basis_sets/6-31g.json --symmetry off'//CONV, 'gas', rc)
      call check(error, rc == 0, "the gas-phase run failed")
      if (allocated(error)) return
      call load('gas', json, error)
      if (allocated(error)) return
      call json%get('dipole moment.vector', vec, found)
      call check(error, found, "no gas-phase dipole")
      if (allocated(error)) return
      gas = vec
      call json%destroy()
      call terco('water_rot.xyz -b basis_sets/6-31g.json --symmetry on'//CONV, 'sym', rc)
      call check(error, rc == 0, "the symmetric run failed")
      if (allocated(error)) return
      call load('sym', json, error)
      if (allocated(error)) return
      call json%get('dipole moment.vector', vec, found)
      call check(error, found, "no symmetric-run dipole")
      if (allocated(error)) return
      sym = vec
      call check(error, all(abs(sym - gas) < 1.0e-6_dp), "the symmetric run's dipole is not the C1 run's, in the input frame: "// &
                 to_string(maxval(abs(sym - gas))))
      if (allocated(error)) return
      call json%destroy()
      call terco('water_rot.xyz -b basis_sets/6-31g.json --symmetry off --pcm cpcm --eps 78.39'//CONV, 'pcm', rc)
      call check(error, rc == 0, "the PCM run failed, exit status "//to_string(rc))
      if (allocated(error)) return
      call load('pcm', json, error)
      if (allocated(error)) return
      call json%get('dipole moment.vector', vec, found)
      call check(error, found, "no PCM dipole")
      if (allocated(error)) return
      pcm = vec
      call check(error, norm2(pcm) > norm2(gas) + 1.0e-3_dp, "the solvent did not polarise the solute's dipole: gas "// &
                 to_string(norm2(gas))//", PCM "//to_string(norm2(pcm)))
      call json%destroy()
   end subroutine test_pcm_symmetry

   subroutine test_frames(error)
      !! Formate (C2v, charged) rotated and moved 2.7 Angstrom off the origin, so the dipole depends on where the origin
      !! is. `--symmetry on` runs in a standard frame and reports in the input frame: its dipole is the C1 run's, which
      !! needs the frame's rotation and shift applied to the nuclei as well as to the density. A named group reports the
      !! standard frame: its dipole is that of a C1 run on the geometry the JSON gives for it.
      type(error_type), allocatable, intent(out) :: error
      type(json_file) :: json
      real(dp) :: c1(3), sym(3), named(3), std(3)
      real(dp), allocatable :: row(:)
      integer :: rc, u, i
      logical :: found
      character(len=*), parameter :: ARGS = 'formate_offset.xyz -b basis_sets/6-31g.json --chrg -1'
      call dipole_of(error, ARGS//' --symmetry off'//CONV, 'frame_c1', c1)
      if (allocated(error)) return
      call dipole_of(error, ARGS//' --symmetry on'//CONV, 'frame_on', sym)
      if (allocated(error)) return
      call check(error, all(abs(sym - c1) < TOL_DIPOLE), "--symmetry on does not report the C1 dipole: "// &
                 to_string(maxval(abs(sym - c1))))
      if (allocated(error)) return
      call check(error, norm2(c1) > 0.1_dp, "the test molecule has no dipole to compare")
      if (allocated(error)) return
      ! the named group: the standard frame, geometry as the JSON reports it
      call dipole_of(error, ARGS//' --symmetry c2v'//CONV, 'frame_c2v', named)
      if (allocated(error)) return
      call load('frame_c2v', json, error)
      if (allocated(error)) return
      open (newunit=u, file=work_dir//'/frame_std.xyz', status='replace', action='write')
      write (u, '(a)') '4'
      write (u, '(a)') 'formate in the standard frame of the C2v run'
      do i = 1, 4
         call json%get('symmetry.geometry('//to_string(i)//')', row, found)
         call check(error, found .and. size(row) == 3, "no geometry row "//to_string(i))
         if (allocated(error)) then
            close (u)
            return
         end if
         write (u, '(a,3(1x,es24.16))') merge('C', merge('H', 'O', i == 2), i == 1), row
      end do
      close (u)
      call json%destroy()
      call terco(work_dir//'/frame_std.xyz -b basis_sets/6-31g.json --chrg -1 --symmetry off'//CONV, 'frame_std', rc)
      call check(error, rc == 0, "the standard-frame run failed")
      if (allocated(error)) return
      call load('frame_std', json, error)
      if (allocated(error)) return
      call json%get('dipole moment.vector', row, found)
      call check(error, found, "no standard-frame dipole")
      if (allocated(error)) return
      std = row
      call json%destroy()
      call check(error, all(abs(named - std) < TOL_DIPOLE), "the named group's dipole is not the standard-frame run's: "// &
                 to_string(maxval(abs(named - std))))
      if (allocated(error)) return
      ! the two frames really differ here (a rotation and a shift of a charged molecule), or the check above says little
      call check(error, maxval(abs(named - c1)) > 0.05_dp, "the standard frame coincides with the input frame")
   end subroutine test_frames

   subroutine dipole_of(error, args, name, mu)
      !! The dipole vector of the CLI run `args`
      type(error_type), allocatable, intent(out) :: error
      character(len=*), intent(in) :: args, name
      real(dp), intent(out) :: mu(3)
      type(json_file) :: json
      real(dp), allocatable :: vec(:)
      integer :: rc
      logical :: found
      mu = 0.0_dp
      call terco(args, name, rc)
      call check(error, rc == 0, name//": the run failed, exit status "//to_string(rc))
      if (allocated(error)) return
      call load(name, json, error)
      if (allocated(error)) return
      call json%get('dipole moment.vector', vec, found)
      call check(error, found .and. size(vec) == 3, name//": no dipole vector")
      if (allocated(error)) return
      mu = vec
      call json%destroy()
   end subroutine dipole_of

   subroutine read_case(icase, name, e_ref, mu_ref, s2_ref, mult_ref, open_shell)
      !! Case `icase` of scf_props.ref. The records are read in file order, so the cases before it are passed over.
      integer, intent(in) :: icase
      character(len=:), allocatable, intent(out) :: name
      real(dp), intent(out) :: e_ref, mu_ref(3), s2_ref, mult_ref
      logical, intent(in) :: open_shell
      character(len=256) :: text
      integer :: u, n, i
      s2_ref = 0.0_dp
      mult_ref = 0.0_dp
      call ref_require('scf_props.ref', u)
      call ref_read_int(u, 'GRID_LEVEL', n)
      call ref_read_int(u, 'NCASE', n)
      do i = 1, icase
         call ref_read_str(u, 'NAME_'//to_string(i), text)
         call ref_read_real(u, 'E_'//to_string(i), e_ref)
         call ref_read_vector(u, 'MU_'//to_string(i), 3, mu_ref)
         if (i >= FIRST_OPEN_SHELL) then
            call ref_read_real(u, 'S2_'//to_string(i), s2_ref)
            call ref_read_real(u, 'MULT_'//to_string(i), mult_ref)
         end if
      end do
      call ref_close(u)
      name = trim(text)
      if (open_shell .neqv. (icase >= FIRST_OPEN_SHELL)) error stop "check_cli_properties: case table out of step"
   end subroutine read_case

   subroutine terco(args, name, rc)
      !! `terco args` from the test directory, its output to <work_dir>/<name>.out and its JSON to <name>.json
      character(len=*), intent(in) :: args, name
      integer, intent(out) :: rc
      call execute_command_line('mkdir -p '//work_dir, exitstat=rc, wait=.true.)
      call execute_command_line(cli_exe//' '//args//' --silent --json '//work_dir//'/'//name//'.json > '// &
                                work_dir//'/'//name//'.out 2>&1', exitstat=rc, wait=.true.)
   end subroutine terco

   subroutine load(name, json, error)
      !! <work_dir>/<name>.json, loaded
      character(len=*), intent(in) :: name
      type(json_file), intent(inout) :: json
      type(error_type), allocatable, intent(out) :: error
      call json%initialize()
      call json%load(filename=work_dir//'/'//name//'.json')
      if (json%failed()) call test_failed(error, "cannot read "//work_dir//'/'//name//'.json')
   end subroutine load

   function get_real(json, key) result(v)
      type(json_file), intent(inout) :: json
      character(len=*), intent(in) :: key
      real(dp) :: v
      logical :: found
      call json%get(key, v, found)
      if (.not. found) v = huge(1.0_dp)
   end function get_real

   function get_text(json, key) result(v)
      type(json_file), intent(inout) :: json
      character(len=*), intent(in) :: key
      character(len=:), allocatable :: v
      logical :: found
      call json%get(key, v, found)
      if (.not. found) v = "<missing>"
   end function get_text

   function slurp(path) result(text)
      character(len=*), intent(in) :: path
      character(len=:), allocatable :: text
      integer :: u, n, ios
      open (newunit=u, file=path, access='stream', form='unformatted', status='old', iostat=ios)
      if (ios /= 0) then
         text = ""
         return
      end if
      inquire (unit=u, size=n)
      allocate (character(len=n) :: text)
      read (u) text
      close (u)
   end function slurp

end module check_cli_properties_suite

program check_cli_properties
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite
   use check_cli_properties_suite, only: collect_cli_properties, cli_exe, work_dir
   implicit none
   character(len=1024) :: arg
   integer :: stat
   call get_command_argument(1, arg); cli_exe = trim(arg)
   call get_command_argument(2, arg); work_dir = trim(arg)
   if (len(cli_exe) == 0 .or. len(work_dir) == 0) then
      write (error_unit, "(a)") "check_cli_properties: usage: check_cli_properties <terco CLI> <scratch dir>"
      error stop 1
   end if
   stat = 0
   call run_testsuite(collect_cli_properties, error_unit, stat, parallel=.false.)
   if (stat > 0) then
      write (error_unit, "(i0, a)") stat, " test(s) failed"
      error stop 1
   end if
end program check_cli_properties
