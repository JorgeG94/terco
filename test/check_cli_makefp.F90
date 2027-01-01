module check_cli_makefp_suite
   !!
   !! The CLI's `--make-efp`: the whole path a user runs (app/main.F90 -> trc_set_makefp, trc_run_scf, trc_run_makefp),
   !! read back from its --json summary:
   !!  1. every field of water's potential, exact, against metalquicha's (makefp_reference.F90);
   !!  2. the same with --df, from a TOML file with a [makefp] table;
   !!  3. the options reach the run, and the JSON lists the stage times;
   !!  4. the .efp file, read back, holds the same potential, and its basis has unit norm; its default name, and a file
   !!     that another program wrote is not replaced;
   !!  5. what is refused, with the reason, before the SCF, and --make-efp-* without --make-efp.
   !! Arguments: the terco executable and a scratch path for its --json output. Run from test/.
   !!
   use pic_types, only: dp
   use pic_strings, only: to_string
   use json_module, only: json_file
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use trc_api, only: trc_basis_t
   use trc_basis_json, only: trc_basis_from_json
   use trc_error, only: error_t
   use trc_test_basis, only: read_xyz
   use makefp_reference, only: makefp_fields_t, compare_makefp, components_to_unit, gamess_order
   implicit none
   private
   public :: collect_cli_makefp, cli_exe, probe

   character(len=1024) :: cli_exe = "", probe = ""

contains

   subroutine collect_cli_makefp(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("CLI --make-efp: every number matches metalquicha's potential", test_exact), &
                  new_unittest("CLI [makefp] table of a TOML file, density-fitted", test_toml), &
                  new_unittest("CLI --make-efp-* reach the run, stage times", test_options), &
                  new_unittest("CLI --make-efp alone: Cartesian and tightly converged", test_alone), &
                  new_unittest("CLI --make-efp: the .efp file holds the potential", test_file), &
                  new_unittest("CLI --make-efp: the .efp file's basis", test_file_basis), &
                  new_unittest("CLI --make-efp: the default .efp name", test_file_name), &
                  new_unittest("CLI --make-efp refusals, before the SCF", test_refusals) &
                  ]
   end subroutine collect_cli_makefp

   subroutine run_cli(error, args, suffix, json)
      !! The CLI with `args` must succeed; its summary is read into `json`.
      type(error_type), allocatable, intent(out) :: error
      character(*), intent(in) :: args, suffix
      type(json_file), intent(out) :: json
      character(len=:), allocatable :: file
      integer :: rc
      file = trim(probe)//suffix
      call execute_command_line(trim(cli_exe)//" "//args//" --make-efp-file "//file//".efp --json "//file//" > "//file//".out 2>&1", exitstat=rc)
      call check(error, rc == 0, "the CLI failed (see "//file//".out)")
      if (allocated(error)) return
      call json%initialize()
      call json%load_file(filename=file)
      call check(error,.not. json%failed(), "the JSON does not load")
   end subroutine run_cli

   subroutine read_potential(error, json, got)
      type(error_type), allocatable, intent(out) :: error
      type(json_file), intent(inout) :: json
      type(makefp_fields_t), intent(out) :: got
      logical :: found
      call json%get("scf energy", got%energy, found)
      call json%get("makefp.expansion points", got%npoint, found)
      call json%get("makefp.localised orbitals", got%nlmo, found)
      call json%get("makefp.occupied orbitals", got%nocc, found)
      call json%get("makefp.basis functions", got%nao, found)
      call json%get("makefp.frequencies", got%nfreq, found)
      call field("multipoles.points", got%points)
      call field("multipoles.masses", got%mass)
      call field("multipoles.nuclear charges", got%nuclear)
      call field("multipoles.electronic charges", got%electronic)
      call field("multipoles.dipoles", got%dipole)
      call field("multipoles.quadrupoles", got%quadrupole)
      call field("multipoles.octupoles", got%octupole)
      call field("screening.screen2", got%screen2)
      call field("screening.screen", got%screen)
      call field("orbitals.centroids", got%centroid)
      call field("orbitals.coefficients", got%orbitals)
      call field("orbitals.fock matrix", got%fock)
      call field("orbitals.canonical coefficients", got%canonical)
      call field("orbitals.canonical energies", got%energies)
      call field("polarizabilities.static", got%static_pol)
      call field("polarizabilities.dynamic", got%dynamic_pol)
      call field("polarizabilities.dipole quadrupole", got%dipquad)
      call field("polarizabilities.quadrupole quadrupole", got%quadquad)

   contains

      subroutine field(name, values)
         character(*), intent(in) :: name
         real(dp), allocatable, intent(out) :: values(:)
         if (allocated(error)) return
         call json%get("makefp."//name, values, found)
         call check(error, found, "the JSON has no makefp."//name)
      end subroutine field

   end subroutine read_potential

   subroutine against_reference(error, args, suffix, reference)
      type(error_type), allocatable, intent(out) :: error
      character(*), intent(in) :: args, suffix, reference
      type(json_file) :: json
      type(makefp_fields_t) :: got
      type(trc_basis_t) :: bas
      type(error_t) :: err
      integer :: natm
      integer, allocatable :: z(:)
      real(dp), allocatable :: r(:, :)
      call run_cli(error, args, suffix, json)
      if (allocated(error)) return
      call read_potential(error, json, got)
      call json%destroy()
      if (allocated(error)) return
      call read_xyz("water_rot.xyz", natm, z, r)
      call trc_basis_from_json("basis_sets/cc-pvdz.json", natm, z, r, bas, err, force_cart=.true.)
      call check(error,.not. err%has_error(), "the basis")
      if (allocated(error)) return
      call components_to_unit(bas, got)
      call compare_makefp(error, reference, got, bas%sh_l(1:bas%nshell))
   end subroutine against_reference

   subroutine test_exact(error)
      type(error_type), allocatable, intent(out) :: error
      call against_reference(error, "water_rot.xyz -b basis_sets/cc-pvdz.json --cart --make-efp --econv 1e-12 "// &
                             "--gconv 1e-10", "", "makefp_water_rot_cc-pvdz_exact.ref")
   end subroutine test_exact

   subroutine test_toml(error)
      type(error_type), allocatable, intent(out) :: error
      call against_reference(error, "makefp_water.toml", ".toml.json", "makefp_water_rot_cc-pvdz_df.ref")
   end subroutine test_toml

   subroutine test_options(error)
      type(error_type), allocatable, intent(out) :: error
      type(json_file) :: json
      character(len=*), parameter :: BASE = "water_rot.xyz -b basis_sets/6-31gs.json --cart --make-efp"
      real(dp), allocatable :: tensors(:), exact(:), plain(:), scaled(:), swept(:)
      real(dp) :: total, stages
      logical :: found
      call run_cli(error, BASE, ".plain.json", json)
      if (allocated(error)) return
      call json%get("makefp.screening.screen2", plain, found)
      call json%get("timings.makefp.total", total, found)
      if (found) call json%get("timings.makefp.stage.screening", stages, found)
      call json%destroy()
      call check(error, found, "the JSON lists the stage times")
      if (allocated(error)) return
      call check(error, total >= stages .and. stages > 0.0_dp, "the stages are part of the total")
      if (allocated(error)) return
      call run_cli(error, BASE//" --make-efp-vdw-scale 0.8 --make-efp-dispersion dipole --make-efp-memory 1", ".vdw.json", json)
      if (allocated(error)) return
      call json%get("makefp.screening.screen2", scaled, found)
      call check(error, maxval(abs(scaled - plain)) > 1.0e-3_dp, "--make-efp-vdw-scale changes nothing")
      if (allocated(error)) return
      call json%info("makefp.polarizabilities.quadrupole quadrupole", found=found)
      call json%destroy()
      call check(error,.not. found, "--make-efp-dispersion dipole still makes quadrupole tensors")
      if (allocated(error)) return
      call run_cli(error, BASE//" --make-efp-shift gamess", ".gamess.json", json)
      if (allocated(error)) return
      call json%get("makefp.polarizabilities.quadrupole quadrupole", tensors, found)
      call json%destroy()
      call run_cli(error, BASE//" --make-efp-shift exact", ".exact.json", json)
      if (allocated(error)) return
      call json%get("makefp.polarizabilities.quadrupole quadrupole", exact, found)
      call json%destroy()
      call check(error, maxval(abs(exact - tensors)) > 1.0e-3_dp, "--make-efp-shift exact changes nothing")
      if (allocated(error)) return
      call run_cli(error, BASE//" --make-efp-screen-sweeps 3", ".sweeps.json", json)
      if (allocated(error)) return
      call json%get("makefp.screening.screen2", swept, found)
      call json%destroy()
      call check(error, maxval(abs(swept - plain)) > 1.0e-3_dp, "--make-efp-screen-sweeps changes nothing")
      if (allocated(error)) return
      call run_cli(error, BASE//" --make-efp-multipoles nearest", ".nearest.json", json)
      if (allocated(error)) return
      call json%get("makefp.multipoles.electronic charges", plain, found)
      call json%destroy()
      call run_cli(error, BASE//" --make-efp-multipoles split", ".split.json", json)
      if (allocated(error)) return
      call json%get("makefp.multipoles.electronic charges", scaled, found)
      call json%destroy()
      call check(error, maxval(abs(scaled - plain)) > 1.0e-3_dp, "--make-efp-multipoles split changes nothing")
      if (allocated(error)) return
      call check(error, abs(sum(scaled) + 10.0_dp) < 1.0e-9_dp, "the split charges do not add up to water's ten electrons")
   end subroutine test_options

   subroutine test_alone(error)
      !! With no other flag a spherical basis is read as Cartesian (25 functions, not 24) and the SCF is converged past
      !! the default 1e-5; an explicit --gconv still wins.
      type(error_type), allocatable, intent(out) :: error
      character(len=*), parameter :: BASE = "water.xyz -b basis_sets/cc-pvdz.json --make-efp"
      type(json_file) :: json
      integer :: nao
      real(dp) :: tight, loose
      logical :: found
      call run_cli(error, BASE, ".alone.json", json)
      if (allocated(error)) return
      call json%get("makefp.basis functions", nao, found)
      if (found) call json%get("scf convergence.final commutator norm", tight, found)
      call json%destroy()
      call check(error, found .and. nao == 25, "the basis is not Cartesian")
      if (allocated(error)) return
      call check(error, tight < 1.0e-7_dp, "the SCF stopped above 1e-7")
      if (allocated(error)) return
      call run_cli(error, BASE//" --gconv 1e-3", ".loose.json", json)
      if (allocated(error)) return
      call json%get("scf convergence.final commutator norm", loose, found)
      call json%destroy()
      call check(error, found .and. loose > 1.0e-7_dp, "--gconv is ignored")
   end subroutine test_alone

   subroutine test_file(error)
      !! Every section with numbers in it, read back and held to metalquicha's potential. The coefficients have eight
      !! decimals where the JSON has sixteen digits, hence the factor of two.
      type(error_type), allocatable, intent(out) :: error
      type(json_file) :: json
      type(makefp_fields_t) :: got
      type(trc_basis_t) :: bas
      type(error_t) :: err
      integer :: natm
      integer, allocatable :: z(:)
      real(dp), allocatable :: r(:, :)
      logical :: found
      call run_cli(error, "water_rot.xyz -b basis_sets/cc-pvdz.json --make-efp --econv 1e-12 --gconv 1e-10", ".file.json", json)
      if (allocated(error)) return
      call json%get("scf energy", got%energy, found)
      call json%destroy()
      call read_xyz("water_rot.xyz", natm, z, r)
      call trc_basis_from_json("basis_sets/cc-pvdz.json", natm, z, r, bas, err, force_cart=.true.)
      call check(error,.not. err%has_error(), "the basis")
      if (allocated(error)) return
      call read_file(error, trim(probe)//".file.json.efp", bas%sh_l(1:bas%nshell), got)
      if (allocated(error)) return
      call compare_makefp(error, "makefp_water_rot_cc-pvdz_exact.ref", got, bas%sh_l(1:bas%nshell), loose=2.0_dp)
   end subroutine test_file

   subroutine read_file(error, file, sh_l, got)
      !! A MAKEFP file into the C ABI's layout and terco's component order
      type(error_type), allocatable, intent(out) :: error
      character(len=*), intent(in) :: file
      integer, intent(in) :: sh_l(:)
      type(makefp_fields_t), intent(inout) :: got
      integer, parameter :: ROW(9) = [1, 2, 3, 2, 3, 3, 1, 1, 2], COL(9) = [1, 2, 3, 1, 1, 2, 2, 3, 3]
      real(dp), allocatable :: v(:), t(:), rounding(:)
      integer, allocatable :: order(:)
      integer :: k, n, a, b, c, d, i, j

      ! Each record's number count, after its label
      call section(error, file, "COORDINATES (BOHR)", v, label=8)
      if (allocated(error)) return
      got%npoint = size(v)/5
      got%points = pack(v, [(mod(i - 1, 5) < 3, i=1, size(v))])
      got%mass = v(4::5)
      call section(error, file, "MONOPOLES", v, label=8)
      if (allocated(error)) return
      got%electronic = v(1::2)
      got%nuclear = v(2::2)
      call section(error, file, "DIPOLES", got%dipole, label=8)
      if (.not. allocated(error)) call section(error, file, "QUADRUPOLES", got%quadrupole, label=8)
      if (.not. allocated(error)) call section(error, file, "OCTUPOLES", got%octupole, label=8)
      if (.not. allocated(error)) call section(error, file, "LMO CENTROIDS", got%centroid, label=3)
      if (.not. allocated(error)) call section(error, file, "SCREEN2", v, label=9)
      if (allocated(error)) return
      got%screen2 = v(2::2)
      call section(error, file, "SCREEN  ", v, label=9)
      if (allocated(error)) return
      got%screen = v(2::2)
      n = size(got%centroid)/3
      got%nlmo = n
      got%nfreq = 12

      call section(error, file, "POLARIZABLE POINTS", v, label=0)
      if (allocated(error)) return
      allocate (got%static_pol(9*n), got%dynamic_pol(9*n*12), got%dipquad(27*n*12), got%quadquad(81*n*12))
      do k = 1, n
         got%static_pol(9*(k - 1) + ROW + 3*(COL - 1)) = v(9*(k - 1) + 1:9*k)
      end do
      call section(error, file, "DYNAMIC POLARIZABLE POINTS", v, label=0)
      if (allocated(error)) return
      do k = 1, 12*n
         got%dynamic_pol(9*(k - 1) + ROW + 3*(COL - 1)) = v(9*(k - 1) + 1:9*k)
      end do
      call section(error, file, "DIPOLE-QUADRUPOLE DYNAMIC", v, label=0)
      if (allocated(error)) return
      call section(error, file, "LMOQQPOL DYNAMIC", t, label=0)
      if (allocated(error)) return
      do k = 0, 12*n - 1
         do a = 0, 2
            do b = 0, 2
               do c = 0, 2
                  got%dipquad(27*k + 1 + a + 3*b + 9*c) = v(27*k + 1 + 9*a + 3*c + b)
                  do d = 0, 2
                     got%quadquad(81*k + 1 + a + 3*b + 9*c + 27*d) = t(81*k + 1 + 27*a + 9*b + 3*c + d)
                  end do
               end do
            end do
         end do
      end do

      call section(error, file, "FOCK MATRIX ELEMENTS", v, label=0, last="LMO CENTROIDS")
      if (allocated(error)) return
      allocate (got%fock(n*n))
      k = 0
      do i = 1, n
         do j = 1, i
            k = k + 1
            got%fock((j - 1)*n + i) = v(k)
            got%fock((i - 1)*n + j) = v(k)
         end do
      end do
      call section(error, file, "CTFOK", got%energies, label=0)
      if (allocated(error)) return
      got%nocc = size(got%energies)
      call section(error, file, "PROJECTION WAVEFUNCTION", got%orbitals, label=5, last="FOCK MATRIX")
      if (.not. allocated(error)) call section(error, file, "CTVEC", got%canonical, label=5, last="CTFOK")
      if (allocated(error)) return
      got%nao = size(got%orbitals)/n
      allocate (order(got%nao), rounding(got%nao))
      call gamess_order(sh_l, order, rounding)
      do i = 1, n
         got%orbitals((i - 1)*got%nao + order) = got%orbitals((i - 1)*got%nao + 1:i*got%nao)
      end do
      do i = 1, got%nao
         got%canonical((i - 1)*got%nao + order) = got%canonical((i - 1)*got%nao + 1:i*got%nao)
      end do
   end subroutine read_file

   subroutine section(error, file, title, values, label, last)
      !! The numbers of the section whose heading starts with `title`, up to `last` (STOP). `label` columns are cut off
      !! every line that starts a record; lines that begin with CT are dropped when there is none.
      type(error_type), allocatable, intent(out) :: error
      character(len=*), intent(in) :: file, title
      real(dp), allocatable, intent(out) :: values(:)
      integer, intent(in) :: label
      character(len=*), intent(in), optional :: last
      character(len=:), allocatable :: finish, digits
      character(len=200) :: line
      integer :: u, ios, i, at
      real(dp) :: x
      logical :: inside
      finish = "STOP"
      if (present(last)) finish = last
      allocate (values(0))
      inside = .false.
      open (newunit=u, file=file, status="old", action="read", iostat=ios)
      do while (ios == 0)
         read (u, "(a)", iostat=ios) line
         if (ios /= 0) exit
         if (.not. inside) then
            inside = index(adjustl(line), title) == 1
            cycle
         end if
         if (index(adjustl(line), finish) == 1) exit
         if (label == 0 .and. line(1:2) == "CT") cycle
         if (label > 0) line(1:label) = ""
         ! Coefficients touch when both signs are negative: a number ends two digits past its E, else at a blank.
         do while (len_trim(line) > 0)
            line = adjustl(line)
            if (line(1:1) == ">") exit
            at = scan(line, " ")
            i = index(line(:at), "E")
            if (i > 0) at = i + 4
            digits = line(:at - 1)
            read (digits, *, iostat=ios) x
            if (ios /= 0) exit
            values = [values, x]
            line = line(at:)
         end do
      end do
      close (u)
      call check(error, size(values) > 0 .and. ios == 0, title//": not in the file, or not numbers")
   end subroutine section

   subroutine test_file_basis(error)
      !! A shell's printed coefficients are those of bare x^l exp(-a r^2), so each contraction has unit norm:
      !! sum c_i c_j (pi/p)^(3/2) (2 l - 1)!!/(2 p)^l = 1 with p = a_i + a_j. Oxygen's 2s and 2p share exponents in 6-31G*.
      type(error_type), allocatable, intent(out) :: error
      type(json_file) :: json
      real(dp), parameter :: PI = acos(-1.0_dp)
      character(len=200) :: line
      character(len=1) :: letter
      character(len=:), allocatable :: letters
      real(dp), allocatable :: a(:), c(:, :)
      real(dp) :: norm, p, valence, xyz(3)
      integer :: u, ios, np, i, j, k, col, l, primitives, columns
      call run_cli(error, "water.xyz -b basis_sets/6-31gs.json --make-efp", ".basis.json", json)
      if (allocated(error)) return
      call json%destroy()
      open (newunit=u, file=trim(probe)//".basis.json.efp", status="old", action="read", iostat=ios)
      do while (ios == 0)
         read (u, "(a)", iostat=ios) line
         if (index(line, " PROJECTION BASIS SET") == 1) exit
      end do
      letters = ""
      primitives = 0
      do while (ios == 0)
         read (u, "(a)", iostat=ios) line
         if (ios /= 0 .or. line == " STOP") exit
         if (len_trim(line) == 0) cycle
         if (line(1:1) == "A") then
            read (line(9:), *) xyz, valence
            letters = letters//line(4:4)//to_string(nint(valence))//":"
            cycle
         end if
         read (line, "(3x,a1,i11)") letter, np
         letters = letters//letter
         columns = merge(2, 1, letter == "L")
         allocate (a(np), c(np, columns))
         do i = 1, np
            read (u, *) k, a(i), c(i, :)
            primitives = primitives + 1
            if (.not. allocated(error)) call check(error, k == primitives, "the primitives are counted through the file")
         end do
         do col = 1, columns
            l = index("SPDF", letter) - 1
            if (letter == "L") l = col - 1
            norm = 0.0_dp
            do j = 1, np
               do i = 1, np
                  p = a(i) + a(j)
                  norm = norm + c(i, col)*c(j, col)*(PI/p)**1.5_dp*product([(real(2*k - 1, dp), k=1, l)])/(2.0_dp*p)**l
               end do
            end do
            if (.not. allocated(error)) call check(error, norm, 1.0_dp, thr=1.0e-6_dp, message="a "//letter//" shell's norm")
         end do
         deallocate (a, c)
      end do
      close (u)
      if (allocated(error)) return
      call check(error, letters == "O6:SLLDH1:SSH1:SS", "the shells and valence charges are "//letters)
   end subroutine test_file_basis

   subroutine test_file_name(error)
      !! <geometry>.efp in the current directory, replaced when terco wrote it and left alone when not
      type(error_type), allocatable, intent(out) :: error
      character(len=:), allocatable :: directory, run
      character(len=80) :: line
      integer :: rc, u, i
      directory = trim(probe)//".dir"
      run = "here=$PWD; cd "//directory//" && "//trim(cli_exe)//" $here/water.xyz -b $here/basis_sets/6-31gs.json "// &
            "--make-efp > out 2>&1"
      call execute_command_line("mkdir -p "//directory//"; rm -f "//directory//"/water.efp", exitstat=rc)
      do i = 1, 2
         call execute_command_line(run, exitstat=rc)
         call check(error, rc == 0, "run "//to_string(i)//" in "//directory//" failed")
         if (allocated(error)) return
      end do
      open (newunit=u, file=directory//"/water.efp", status="old", action="read", iostat=rc)
      call check(error, rc == 0, "no water.efp in the current directory")
      if (allocated(error)) return
      close (u)
      open (newunit=u, file=directory//"/water.efp", status="replace", action="write")
      write (u, "(a)") "not", "terco's"
      close (u)
      call execute_command_line(run, exitstat=rc)
      open (newunit=u, file=directory//"/water.efp", status="old", action="read")
      read (u, "(a)") line
      close (u, status="delete")
      call check(error, rc /= 0 .and. line == "not", "a file terco did not write is replaced")
   end subroutine test_file_name

   subroutine test_refusals(error)
      type(error_type), allocatable, intent(out) :: error
      character(len=*), parameter :: GEOMETRY = "water.xyz -b basis_sets/6-31gs.json"
      character(len=*), parameter :: BASE = GEOMETRY//" --cart --make-efp"
      call refused(BASE//" -f pbe", "Hartree-Fock reference")
      call refused(BASE//" --uhf 2", "closed shell")
      call refused(BASE//" --pcm cpcm --eps 78.3553", "--pcm")
      call refused(BASE//" --rimp2", "--rimp2")
      call refused(BASE//" --riccsd", "--riccsd")
      call refused(BASE//" --tddft", "--tddft")
      call refused(BASE//" --opt", "--opt")
      call refused(BASE//" --symmetry c2v", "symmetry")
      call refused(BASE//" --make-efp-memory 1e-7", "against a limit")
      call refused(BASE//" --make-efp-memory 1e-7 --make-efp-solver dense", "the dense response")
      call refused(BASE//" --make-efp-memory 1e-7 --make-efp-solver iterative", "the iterative response")
      call refused(BASE//" --make-efp-solver cg", "must be auto, dense or iterative")
      call refused(BASE//" --make-efp-tolerance 1", "between 0 and 1")
      call refused(BASE//" --make-efp-iterations 0", "at least 1")
      call refused(GEOMETRY//" --make-efp-solver dense", "need --make-efp")
      call refused(BASE//" --make-efp-dispersion octupole", "must be all or dipole")
      call refused(BASE//" --make-efp-multipoles stone", "must be nearest or split")
      call refused(GEOMETRY//" --make-efp-multipoles split", "need --make-efp")
      call refused(BASE//" --make-efp-shift stone", "must be gamess or exact")
      call refused(BASE//" --make-efp-vdw-scale 0", "must be positive")
      call refused(BASE//" --make-efp-screen-sweeps 0", "at least 1")
      call refused(GEOMETRY//" --make-efp-vdw-scale 0.8", "need --make-efp")
      call refused(GEOMETRY//" --make-efp-file water.efp", "need --make-efp")
      call refused(BASE//" --make-efp-file no_such_directory/water.efp", "cannot write no_such_directory/water.efp")

   contains

      subroutine refused(args, reason)
         !! The CLI must exit non-zero, print `reason` and never start the SCF
         character(*), intent(in) :: args, reason
         character(len=:), allocatable :: file
         character(len=1024) :: line
         logical :: seen, scf
         integer :: rc, u, ios
         if (allocated(error)) return
         file = trim(probe)//".refusal.out"
         call execute_command_line(trim(cli_exe)//" "//args//" > "//file//" 2>&1", exitstat=rc)
         seen = .false.
         scf = .false.
         open (newunit=u, file=file, status="old", action="read", iostat=ios)
         do while (ios == 0)
            read (u, "(a)", iostat=ios) line
            if (ios /= 0) exit
            seen = seen .or. index(line, reason) > 0
            scf = scf .or. index(line, "TOTAL ENERGY") > 0
         end do
         close (u)
         call check(error, rc /= 0 .and. seen .and. .not. scf, args//": expected a refusal that says '"//reason// &
                    "' before the SCF, exit code "//to_string(rc))
      end subroutine refused

   end subroutine test_refusals

end module check_cli_makefp_suite

program check_cli_makefp
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite
   use check_cli_makefp_suite, only: collect_cli_makefp, cli_exe, probe
   implicit none
   integer :: stat
   call get_command_argument(1, cli_exe)
   call get_command_argument(2, probe)
   stat = 0
   call run_testsuite(collect_cli_makefp, error_unit, stat, parallel=.false.)
   if (stat > 0) then
      write (error_unit, "(i0, a)") stat, " test(s) failed"
      error stop 1
   end if
end program check_cli_makefp
