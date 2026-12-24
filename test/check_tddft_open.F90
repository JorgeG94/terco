module check_tddft_open_suite
   !!
   !! Excitation energies of an unrestricted reference and collinear spin flip (trc_tddft_open, through trc_tddft_run).
   !! Mode "anchors", against pyscf on terco's own grid (generate.py, `tddft_open_*` cases):
   !!  1. the lowest unrestricted TDA and RPA roots and their oscillator strengths against the dense response matrix;
   !!  2. for a triplet reference the spin-flip roots and <S^2> of each against the matrix written out from
   !!     four-index integrals;
   !!  3. the spin-resolved f_xc: its action against a central difference of the UKS potential, for two pairs of spin
   !!     densities at once, with the basis values resident, recomputed per batch, and one pair at a time.
   !! Mode "extras":
   !!  4. the closed-shell limit: a UHF/UKS run of water gives terco's singlets and triplets in one list;
   !!  5. the hydrogen atom, exactly: its roots are differences of the core Hamiltonian's eigenvalues;
   !!  6. OH: the RPA drops the rotation of the pi hole and gives metalquicha's roots, the TDA keeps it;
   !!  7. metalquicha's pinned spin-flip roots and <S^2> of triplet CH2, HF and BHHLYP;
   !!  8. a pure functional's spin-flip roots are orbital differences and take no matvec;
   !!  9. an unstable reference and every refusal, by name.
   !!
   !! Arguments: xyz basis.json molname bastag space(cart|sph) funcname unpaired probe.bin [mode]. Run from test/.
   !!
   use pic_types, only: dp, int64
   use pic_strings, only: to_string
   use pic_logger, only: global_logger
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use trc_api, only: trc_basis_t, trc_pairlist_t, trc_bind_device
   use trc_linalg, only: trc_linalg_t
   use trc_error, only: error_t
   use trc_scf_driver, only: trc_scf_options_t, trc_scf_result_t, trc_scf_run
   use trc_xc_batch, only: trc_xc_grid_t
   use trc_xc_functional, only: trc_xc_functional_t, xc_functional_by_name
   use trc_xc, only: trc_xc_fxc_cache_t, trc_xc_fxc_rks_apply_many, trc_xc_uks, trc_xc_result_t
   use trc_integrals, only: trc_1e
   use trc_tddft_run, only: trc_tddft_run_options_t, trc_tddft_run_result_t, trc_tddft_run_solve, &
                            trc_tddft_run_gradient, TDDFT_SPIN_SINGLET, &
                            TDDFT_SPIN_TRIPLET, TDDFT_SPIN_BOTH, TDDFT_SPIN_UNRESTRICTED, TDDFT_SPIN_FLIP
   use trc_test_basis, only: read_xyz
   use trc_basis_json, only: trc_basis_from_json
   use pyscf_ref_io, only: ref_require, ref_close, ref_read_real, ref_read_vector
   implicit none
   private
   public :: collect_check_tddft_open
   public :: xyz_arg, basis_arg, molname_arg, bastag_arg, space_arg, funcname_arg, unpaired_arg, probe_arg, mode_arg

   real(dp), parameter :: TOL_OMEGA = 1.0e-8_dp
   real(dp), parameter :: TOL_OSC = 1.0e-7_dp
   real(dp), parameter :: TOL_S2 = 1.0e-7_dp
   real(dp), parameter :: THRESH = 1.0e-12_dp
   integer, parameter :: NROOTS = 5, NFLIP = 4

   character(len=256) :: xyz_arg = "nh2.xyz"
   character(len=256) :: basis_arg = "basis_sets/6-31gs.json"
   character(len=16) :: molname_arg = "nh2"
   character(len=16) :: bastag_arg = "631gs"
   character(len=16) :: space_arg = "cart"
   character(len=16) :: funcname_arg = "hf"
   integer :: unpaired_arg = 1
   character(len=256) :: probe_arg = "tddft_open_probe.bin"
   character(len=16) :: mode_arg = "anchors"

   type :: molecule_t
      !! A molecule with its converged unrestricted SCF.
      logical :: ready = .false.
      integer :: na = 0, nb = 0, natm = 0
      integer, allocatable :: z(:)
      real(dp), allocatable :: r(:, :)
      type(trc_basis_t) :: bas
      type(trc_linalg_t) :: la
      type(trc_scf_options_t) :: sopts
      type(trc_scf_result_t) :: scf
   end type molecule_t

   type :: fixture_t
      logical :: solved = .false.
      type(molecule_t) :: mol
      type(trc_tddft_run_result_t) :: tda, rpa, flip
   end type fixture_t

   type(fixture_t), save :: fx

contains

   subroutine collect_check_tddft_open(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      if (trim(mode_arg) == "extras") then
         testsuite = [ &
                     new_unittest("closed-shell limit: singlets and triplets together", test_closed_shell), &
                     new_unittest("the hydrogen atom against its core Hamiltonian", test_hydrogen), &
                     new_unittest("OH: the zero mode of a degenerate open shell", test_oh), &
                     new_unittest("spin flip: metalquicha's pinned roots and <S^2>", test_flip_pinned), &
                     new_unittest("spin flip of a pure functional", test_flip_pure), &
                     new_unittest("an unstable reference is named", test_unstable), &
                     new_unittest("refusals", test_refusals) &
                     ]
      else if (trim(funcname_arg) == "hf") then
         testsuite = [ &
                     new_unittest("unrestricted roots vs pyscf", test_roots), &
                     new_unittest("spin-flip roots vs pyscf", test_flip), &
                     new_unittest("release", test_release) &
                     ]
      else
         testsuite = [ &
                     new_unittest("spin-resolved kernel vs differences of the UKS potential", test_kernel), &
                     new_unittest("unrestricted roots vs pyscf", test_roots), &
                     new_unittest("spin-flip roots vs pyscf", test_flip), &
                     new_unittest("release", test_release) &
                     ]
      end if
   end subroutine collect_check_tddft_open

   subroutine scf_settings(sopts, func)
      type(trc_scf_options_t), intent(inout) :: sopts
      character(len=*), intent(in) :: func
      sopts%conv_energy = 1.0e-12_dp
      sopts%conv_density = 1.0e-10_dp
      sopts%conv_diis = 1.0e-10_dp
      sopts%max_iteration = 300
      sopts%grid_level = 3
      sopts%unrestricted = .true.
      if (func /= "hf") sopts%functional = func
   end subroutine scf_settings

   subroutine molecule_build(mol, xyz, basis, cart, func, unpaired, error)
      type(molecule_t), intent(inout) :: mol
      character(len=*), intent(in) :: xyz, basis, func
      logical, intent(in) :: cart
      integer, intent(in) :: unpaired
      type(error_type), allocatable, intent(out) :: error
      integer :: nelec, dev

      dev = trc_bind_device(0)
      call read_xyz(xyz, mol%natm, mol%z, mol%r)
      nelec = nint(sum(real(mol%z, dp)))
      mol%na = (nelec + unpaired)/2
      mol%nb = nelec - mol%na
      call molecule_run(mol, basis, cart, func, error)
   end subroutine molecule_build

   subroutine molecule_run(mol, basis, cart, func, error)
      !! The basis and the unrestricted SCF of a molecule whose nuclei and occupations are set.
      type(molecule_t), intent(inout) :: mol
      character(len=*), intent(in) :: basis, func
      logical, intent(in) :: cart
      type(error_type), allocatable, intent(out) :: error
      type(error_t) :: err

      call trc_basis_from_json(basis, mol%natm, mol%z, mol%r, mol%bas, err, force_cart=cart)
      call check(error, .not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call mol%bas%to_device()
      call mol%la%init(mol%bas%nao)
      mol%ready = .true.
      call scf_settings(mol%sopts, func)
      call trc_scf_run(mol%bas, mol%na, mol%nb, mol%sopts, mol%scf, la=mol%la)
      call check(error, mol%scf%converged, "the unrestricted SCF did not converge")
   end subroutine molecule_run

   subroutine molecule_release(mol)
      type(molecule_t), intent(inout) :: mol
      if (.not. mol%ready) return
      call mol%la%release()
      call mol%bas%release()
      mol%ready = .false.
   end subroutine molecule_release

   subroutine solve(mol, spin, tda, nr, res)
      type(molecule_t), intent(inout) :: mol
      integer, intent(in) :: spin, nr
      logical, intent(in) :: tda
      type(trc_tddft_run_result_t), intent(inout) :: res
      type(trc_tddft_run_options_t) :: o
      o%nroots = nr
      o%conv_tol = 1.0e-9_dp
      o%tda = tda
      o%spin = spin
      o%nbeta = mol%nb
      call trc_tddft_run_solve(mol%bas, mol%la, mol%scf, mol%na, mol%sopts, o, res)
   end subroutine solve

   subroutine fixture_build(error)
      !! The molecule of the arguments, its solves and, for a triplet, its spin flip.
      type(error_type), allocatable, intent(out) :: error
      if (fx%solved) return
      call check(error, .not. fx%mol%ready, "fixture setup failed in an earlier test; nothing to compare")
      if (allocated(error)) return
      call molecule_build(fx%mol, trim(xyz_arg), trim(basis_arg), trim(space_arg) == "cart", trim(funcname_arg), &
                          unpaired_arg, error)
      if (allocated(error)) return
      ! The default spin, as a caller who asks for nothing gets it.
      call solve(fx%mol, TDDFT_SPIN_SINGLET, .true., NROOTS, fx%tda)
      call check(error, fx%tda%converged, "the TDA failed: "//fx%tda%err%get_message())
      if (allocated(error)) return
      call solve(fx%mol, TDDFT_SPIN_SINGLET, .false., NROOTS, fx%rpa)
      call check(error, fx%rpa%converged, "the RPA failed: "//fx%rpa%err%get_message())
      if (allocated(error)) return
      if (unpaired_arg > 1) then
         call solve(fx%mol, TDDFT_SPIN_FLIP, .true., NFLIP, fx%flip)
         call check(error, fx%flip%converged, "the spin flip failed: "//fx%flip%err%get_message())
         if (allocated(error)) return
      end if
      fx%solved = .true.
      call write_probe()
   end subroutine fixture_build

   subroutine write_probe()
      !! Terco's numbers and its grid, for generate.py's tddft_open cases.
      integer :: unit
      open (newunit=unit, file=trim(probe_arg), access="stream", form="unformatted", status="replace")
      write (unit) int(merge(fx%mol%bas%nao_sph, fx%mol%bas%nao, fx%mol%bas%spherical), int64), int(fx%mol%natm, int64), &
         int(fx%mol%na, int64), int(fx%mol%nb, int64), int(NROOTS, int64), int(merge(NFLIP, 0, unpaired_arg > 1), int64)
      write (unit) molname_arg, bastag_arg, space_arg, funcname_arg
      write (unit) fx%mol%scf%energy
      write (unit) fx%tda%omega, fx%tda%osc, fx%rpa%omega, fx%rpa%osc
      if (unpaired_arg > 1) write (unit) fx%flip%omega, fx%flip%spin_square
      if (allocated(fx%mol%scf%grid_w)) then
         write (unit) int(size(fx%mol%scf%grid_w), int64)
         write (unit) fx%mol%scf%grid_r, fx%mol%scf%grid_w
      else
         write (unit) 0_int64
      end if
      close (unit)
   end subroutine write_probe

   subroutine compare(error, u, tag, x, tol)
      type(error_type), allocatable, intent(out) :: error
      integer, intent(in) :: u
      character(len=*), intent(in) :: tag
      real(dp), intent(in) :: x(:), tol
      real(dp) :: ref(size(x)), d
      call ref_read_vector(u, tag, size(x), ref)
      d = maxval(abs(x - ref))
      call global_logger%info("open shell "//trim(molname_arg)//"/"//trim(bastag_arg)//"/"//trim(funcname_arg)//" "//tag// &
                              ": max|d| "//to_string(d, "es10.2"))
      call check(error, d < tol, tag//" vs pyscf, "//to_string(d, "es10.2"))
   end subroutine compare

   subroutine open_reference(u)
      integer, intent(out) :: u
      call ref_require("tddft_open_"//trim(molname_arg)//"_"//trim(bastag_arg)//"_"//trim(funcname_arg)//".ref", u)
   end subroutine open_reference

   subroutine test_roots(error)
      type(error_type), allocatable, intent(out) :: error
      real(dp) :: e_ref
      integer :: u

      call fixture_build(error)
      if (allocated(error)) return
      call open_reference(u)
      call ref_read_real(u, "E_SCF", e_ref)
      call check(error, abs(fx%mol%scf%energy - e_ref) < 1.0e-8_dp, "E_SCF vs pyscf (another solution?), "// &
                 to_string(fx%mol%scf%energy - e_ref, "es10.2"))
      if (.not. allocated(error)) call compare(error, u, "OMEGA_TDA", fx%tda%omega, TOL_OMEGA)
      if (.not. allocated(error)) call compare(error, u, "OSC_TDA", fx%tda%osc, TOL_OSC)
      if (.not. allocated(error)) call compare(error, u, "OMEGA_RPA", fx%rpa%omega, TOL_OMEGA)
      if (.not. allocated(error)) call compare(error, u, "OSC_RPA", fx%rpa%osc, TOL_OSC)
      call ref_close(u)
      if (allocated(error)) return
      call check(error, all(fx%tda%spin == TDDFT_SPIN_UNRESTRICTED), "the roots must be labelled unrestricted")
      if (allocated(error)) return
      call check(error, .not. allocated(fx%tda%spin_square) .and. all(fx%tda%hole_spin == fx%tda%particle_spin), &
                 "a spin-conserving root has a pair of one spin and no <S^2>")
   end subroutine test_roots

   subroutine test_flip(error)
      type(error_type), allocatable, intent(out) :: error
      character(len=*), parameter :: BEFORE(4) = [character(len=9) :: "OMEGA_TDA", "OSC_TDA", "OMEGA_RPA", "OSC_RPA"]
      real(dp) :: skip(NROOTS)
      integer :: u, k

      call fixture_build(error)
      if (allocated(error) .or. unpaired_arg < 2) return
      ! The file is read in order.
      call open_reference(u)
      call ref_read_real(u, "E_SCF", skip(1))
      do k = 1, 4
         call ref_read_vector(u, trim(BEFORE(k)), NROOTS, skip)
      end do
      call compare(error, u, "OMEGA_FLIP", fx%flip%omega, TOL_OMEGA)
      if (.not. allocated(error)) call compare(error, u, "S2_FLIP", fx%flip%spin_square, TOL_S2)
      call ref_close(u)
      if (allocated(error)) return
      call check(error, all(fx%flip%spin == TDDFT_SPIN_FLIP) .and. all(fx%flip%hole_spin == 1) .and. &
                 all(fx%flip%particle_spin == 2) .and. all(fx%flip%osc == 0.0_dp), "spin-flip labels")
   end subroutine test_flip

   subroutine test_kernel(error)
      !! Two pairs of symmetric spin densities at once, each the reference density with its own sign pattern, so alpha
      !! and beta differ and neither has the molecule's symmetry; the difference is of trc_xc_uks's potentials.
      type(error_type), allocatable, intent(out) :: error
      real(dp), parameter :: H = 1.0e-3_dp, TOL_FD = 1.0e-5_dp, SGN(2) = [1.0_dp, -1.0_dp]
      character(len=16), parameter :: HOW(3) = [character(len=16) :: "resident", "recomputed", "one pair a pass"]
      type(trc_xc_functional_t) :: func
      type(trc_xc_grid_t) :: xg
      type(trc_xc_fxc_cache_t) :: cache
      type(trc_xc_result_t) :: xres
      real(dp), allocatable :: d(:, :, :), m(:, :, :), dab(:, :, :), vab(:, :, :), vd(:, :, :), vt(:, :, :)
      real(dp) :: diff, big
      integer :: n, i, j, k, p, s, way

      call fixture_build(error)
      if (allocated(error)) return
      if (fx%mol%bas%spherical) return   ! the kernels are Cartesian; the Cartesian programs run this
      call check(error, xc_functional_by_name(trim(funcname_arg), func), "no functional "//trim(funcname_arg))
      if (allocated(error)) return
      call xg%build(size(fx%mol%scf%grid_w), fx%mol%scf%grid_r, fx%mol%scf%grid_w, fx%mol%bas)
      call xg%to_device()
      n = fx%mol%bas%nao
      d = fx%mol%scf%dmat
      allocate (m(n, n, 4), dab(n, n, 2), vab(n, n, 2), vd(n, n, 4), vt(n, n, 4))
      do k = 1, 4
         s = mod(k - 1, 2) + 1
         do j = 1, n
            do i = 1, n
               m(i, j, k) = d(i, j, s)*cos((0.4_dp + 0.3_dp*k)*real(i + j, dp))
            end do
         end do
      end do
      vd = 0.0_dp
      do p = 1, 2
         do k = 1, 2
            dab = d + SGN(k)*H*m(:, :, 2*p - 1:2*p)
            !$acc enter data copyin(dab) create(vab)
            call trc_xc_uks(fx%mol%bas, xg, func, dab, vab, xres)
            !$acc exit data delete(dab) copyout(vab)
            vd(:, :, 2*p - 1:2*p) = vd(:, :, 2*p - 1:2*p) + SGN(k)*vab/(2.0_dp*H)
         end do
      end do
      do way = 1, 3
         if (way == 2) then
            call cache%setup_polar(fx%mol%bas, xg, func, d, res_budget=0_int64)
         else
            call cache%setup_polar(fx%mol%bas, xg, func, d)
         end if
         call check(error, (cache%nres == 0) .eqv. (way == 2), "the residency the budget asks for")
         if (allocated(error)) exit
         vt = 0.0_dp
         !$acc enter data copyin(m)
         ! A budget of one double leaves room for no pair, and a pass still takes one.
         call trc_xc_fxc_rks_apply_many(fx%mol%bas, xg, cache, 4, m, vt, budget=merge(1_int64, 0_int64, way == 3))
         !$acc exit data delete(m)
         call cache%release()
         diff = maxval(abs(vt - vd))
         big = minval([(maxval(abs(vt(:, :, k))), k=1, 4)])
         call global_logger%info("polar kernel "//trim(funcname_arg)//", "//trim(HOW(way))//": max|d v| "// &
                                 to_string(diff, "es10.2")//" of "//to_string(big, "es10.2"))
         call check(error, big > 1.0e-3_dp, "a perturbation gives no response")
         if (allocated(error)) exit
         call check(error, diff < TOL_FD*big, "polar kernel ("//trim(HOW(way))//") vs finite differences, "// &
                    to_string(diff, "es10.2"))
         if (allocated(error)) exit
      end do
      call xg%release()
   end subroutine test_kernel

   subroutine test_closed_shell(error)
      !! Water run as UHF/UKS: the lowest roots are those of both manifolds, the singlets with their strengths.
      type(error_type), allocatable, intent(out) :: error
      character(len=8), parameter :: FUNCS(3) = [character(len=8) :: "hf", "pbe", "b3lyp"]
      type(molecule_t) :: mol
      type(trc_scf_options_t) :: ropts
      type(trc_scf_result_t) :: rscf
      type(trc_tddft_run_options_t) :: o
      type(trc_tddft_run_result_t) :: u, both
      real(dp) :: dw, df
      integer :: f, k

      do f = 1, size(FUNCS)
         call molecule_build(mol, "water.xyz", "basis_sets/6-31gs.json", .true., trim(FUNCS(f)), 0, error)
         if (allocated(error)) exit
         call check(error, mol%scf%nspin == 2, "the closed shell must run unrestricted")
         if (allocated(error)) exit
         call scf_settings(ropts, trim(FUNCS(f)))
         ropts%unrestricted = .false.
         call trc_scf_run(mol%bas, mol%na, mol%nb, ropts, rscf, la=mol%la)
         do k = 1, 2
            call solve(mol, TDDFT_SPIN_UNRESTRICTED, k == 1, 6, u)
            call check(error, u%converged, "the unrestricted solve failed: "//u%err%get_message())
            if (allocated(error)) exit
            o%nroots = 6
            o%conv_tol = 1.0e-9_dp
            o%tda = k == 1
            o%spin = TDDFT_SPIN_BOTH
            call trc_tddft_run_solve(mol%bas, mol%la, rscf, mol%na, ropts, o, both)
            call check(error, both%converged, "the restricted solves failed: "//both%err%get_message())
            if (allocated(error)) exit
            dw = maxval(abs(u%omega - both%omega(1:6)))
            df = maxval(abs(u%osc - both%osc(1:6)))
            call global_logger%info("closed-shell limit "//trim(FUNCS(f))//merge(" TDA", " RPA", k == 1)//": |d omega| "// &
                                    to_string(dw, "es10.2")//", |d f| "//to_string(df, "es10.2"))
            call check(error, any(both%spin(1:6) == TDDFT_SPIN_SINGLET) .and. any(both%spin(1:6) == TDDFT_SPIN_TRIPLET), &
                       "the comparison must hold both manifolds")
            if (allocated(error)) exit
            call check(error, dw < 1.0e-8_dp, trim(FUNCS(f))//": the roots differ, "//to_string(dw, "es10.2"))
            if (allocated(error)) exit
            call check(error, df < 1.0e-7_dp, trim(FUNCS(f))//": the strengths differ, "//to_string(df, "es10.2"))
            if (allocated(error)) exit
         end do
         call molecule_release(mol)
         if (allocated(error)) exit
      end do
      call molecule_release(mol)
   end subroutine test_closed_shell

   subroutine test_hydrogen(error)
      !! One electron has no interaction, so with exact exchange every root is a difference of the core Hamiltonian's
      !! eigenvalues; and the spin without electrons takes part with zero pairs.
      type(error_type), allocatable, intent(out) :: error
      type(molecule_t) :: mol
      type(trc_tddft_run_result_t) :: res
      type(trc_pairlist_t) :: pl
      real(dp), allocatable :: s(:, :), t(:, :), v(:, :), w(:), work(:)
      integer :: n, info
      external :: dsygv

      call molecule_build(mol, "h_atom.xyz", "basis_sets/d-aug-cc-pvdz.json", .true., "hf", 1, error)
      if (.not. allocated(error)) then
         n = mol%bas%nao
         allocate (s(n, n), t(n, n), v(n, n), w(n), work(10*n))
         call pl%build(mol%bas, THRESH)
         call pl%to_device()
         call trc_1e(mol%bas, pl, s, t, v)
         call pl%release()
         t = t + v
         call dsygv(1, "N", "U", n, t, n, s, n, w, work, size(work), info)
         call solve(mol, TDDFT_SPIN_SINGLET, .true., 6, res)
         call check(error, res%converged .and. info == 0, "hydrogen: "//res%err%get_message())
      end if
      if (.not. allocated(error)) then
         call global_logger%info("hydrogen atom: |d omega| "//to_string(maxval(abs(res%omega - (w(2:7) - w(1)))), "es10.2"))
         call check(error, maxval(abs(res%omega - (w(2:7) - w(1)))) < 1.0e-8_dp, "hydrogen's roots are not its orbitals'")
      end if
      call molecule_release(mol)
   end subroutine test_hydrogen

   subroutine test_oh(error)
      type(error_type), allocatable, intent(out) :: error
      real(dp), parameter :: ROOTS(5) = [0.169746047603_dp, 0.321231703394_dp, 0.37011404223_dp, 0.415769391795_dp, &
                                         0.453280298002_dp]
      real(dp), parameter :: STRENGTH(5) = [0.002813257377_dp, 0.002835697688_dp, 0.018691764559_dp, 0.004312164586_dp, &
                                            0.019019968758_dp]
      !! metalquicha's pinned UHF RPA of OH in cc-pVDZ (cpu_oh_cc-pvdz_rpa_unrestricted), PySCF's numbers.
      type(molecule_t) :: mol
      type(trc_tddft_run_result_t) :: rpa, tda

      call molecule_build(mol, "oh.xyz", "basis_sets/cc-pvdz.json", .false., "hf", 1, error)
      if (.not. allocated(error)) then
         call solve(mol, TDDFT_SPIN_SINGLET, .false., 5, rpa)
         call check(error, rpa%converged, "OH RPA: "//rpa%err%get_message())
      end if
      if (.not. allocated(error)) then
         call global_logger%info("OH RPA: |d omega| "//to_string(maxval(abs(rpa%omega - ROOTS)), "es10.2"))
         call check(error, maxval(abs(rpa%omega - ROOTS)) < 5.0e-9_dp .and. maxval(abs(rpa%osc - STRENGTH)) < 1.0e-7_dp, &
                    "OH RPA vs the pinned roots")
      end if
      if (.not. allocated(error)) call check(error, rpa%td%nzero_modes == 1, "one zero mode, the rotation of the pi hole")
      if (.not. allocated(error)) then
         call solve(mol, TDDFT_SPIN_SINGLET, .true., 2, tda)
         call check(error, tda%converged .and. tda%omega(1) > 1.0e-3_dp .and. tda%omega(1) < 1.0e-2_dp, &
                    "the TDA keeps the rotation at a small energy")
      end if
      call molecule_release(mol)
   end subroutine test_oh

   subroutine test_flip_pinned(error)
      !! metalquicha's validation decks cpu_ch2_sto-3g_sf-tda and cpu_ch2_sto-3g_bhhlyp_sf-tda.
      type(error_type), allocatable, intent(out) :: error
      character(len=8), parameter :: FUNCS(2) = [character(len=8) :: "hf", "bhhlyp"]
      real(dp), parameter :: ROOTS(4, 2) = reshape([0.0061093203_dp, 0.0837330033_dp, 0.1091507341_dp, 0.2118764414_dp, &
                                                    0.048502744_dp, 0.0698030541_dp, 0.0972975757_dp, 0.1638916457_dp], [4, 2])
      real(dp), parameter :: S2(4, 2) = reshape([2.04838733_dp, 0.01954005_dp, 0.03150550_dp, 0.05259100_dp, &
                                                 2.01307082_dp, 0.00710599_dp, 0.01461026_dp, 0.02062273_dp], [4, 2])
      type(molecule_t) :: mol
      type(trc_tddft_run_result_t) :: res
      integer :: f

      do f = 1, 2
         call molecule_build(mol, "ch2_triplet.xyz", "basis_sets/sto-3g.json", .false., trim(FUNCS(f)), 2, error)
         if (allocated(error)) exit
         call solve(mol, TDDFT_SPIN_FLIP, .true., 4, res)
         call check(error, res%converged, "CH2 spin flip: "//res%err%get_message())
         if (allocated(error)) exit
         call global_logger%info("CH2 spin flip "//trim(FUNCS(f))//": |d omega| "// &
                                 to_string(maxval(abs(res%omega - ROOTS(:, f))), "es10.2")//", |d <S^2>| "// &
                                 to_string(maxval(abs(res%spin_square - S2(:, f))), "es10.2"))
         ! BHHLYP's pins are PySCF's on its own grid, hence metalquicha's own 5e-8.
         call check(error, maxval(abs(res%omega - ROOTS(:, f))) < merge(5.0e-9_dp, 5.0e-8_dp, f == 1), &
                    "CH2 spin-flip roots vs metalquicha")
         if (allocated(error)) exit
         call check(error, maxval(abs(res%spin_square - S2(:, f))) < merge(5.0e-8_dp, 5.0e-7_dp, f == 1), &
                    "CH2 <S^2> vs metalquicha")
         if (allocated(error)) exit
         call molecule_release(mol)
      end do
      call molecule_release(mol)
   end subroutine test_flip_pinned

   subroutine test_flip_pure(error)
      type(error_type), allocatable, intent(out) :: error
      type(molecule_t) :: mol
      type(trc_tddft_run_result_t) :: res

      call molecule_build(mol, "ch2_triplet.xyz", "basis_sets/sto-3g.json", .false., "pbe", 2, error)
      if (.not. allocated(error)) then
         call solve(mol, TDDFT_SPIN_FLIP, .true., 3, res)
         call check(error, res%converged, "PBE spin flip: "//res%err%get_message())
      end if
      if (.not. allocated(error)) then
         call check(error, res%td%nmatvec == 0 .and. res%iterations == 0, "uncoupled roots take no matvec")
      end if
      if (.not. allocated(error)) then
         associate (ea => mol%scf%eps(:, 1), eb => mol%scf%eps(:, 2))
            call check(error, abs(res%omega(1) - (eb(mol%nb + 1) - ea(mol%na))) < 1.0e-12_dp .and. &
                       all(res%omega(2:) >= res%omega(:2)) .and. &
                       abs(res%omega(2) - min(eb(mol%nb + 2) - ea(mol%na), eb(mol%nb + 1) - ea(mol%na - 1))) < 1.0e-12_dp, &
                       "the roots are the lowest beta - alpha orbital differences")
         end associate
      end if
      call molecule_release(mol)
   end subroutine test_flip_pure

   subroutine test_unstable(error)
      !! H2 at 2.5 angstrom, run unrestricted from a spin-symmetric guess: it stays on the RHF solution, which is not
      !! the lowest one.
      type(error_type), allocatable, intent(out) :: error
      type(molecule_t) :: mol
      type(trc_tddft_run_result_t) :: res
      integer :: k

      mol%natm = 2
      mol%z = [1, 1]
      mol%r = reshape([0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 2.5_dp/0.529177210903_dp], [3, 2])
      mol%na = 1
      mol%nb = 1
      call molecule_run(mol, "basis_sets/6-31gs.json", .true., "hf", error)
      do k = 1, 2
         if (allocated(error)) exit
         call solve(mol, TDDFT_SPIN_SINGLET, k == 1, 1, res)
         call check(error, .not. res%converged .and. .not. allocated(res%omega) .and. &
                    index(res%err%get_message(), "unrestricted reference is unstable") > 0, "H2: "//res%err%get_message())
      end do
      call molecule_release(mol)
   end subroutine test_unstable

   subroutine expect(error, mol, o, sopts, words)
      !! The solve is refused before any work, with `words` in the message.
      type(error_type), allocatable, intent(out) :: error
      type(molecule_t), intent(inout) :: mol
      type(trc_tddft_run_options_t), intent(in) :: o
      type(trc_scf_options_t), intent(in) :: sopts
      character(len=*), intent(in) :: words
      type(trc_tddft_run_options_t) :: opts
      type(trc_tddft_run_result_t) :: res
      opts = o
      opts%nbeta = mol%nb
      call trc_tddft_run_solve(mol%bas, mol%la, mol%scf, mol%na, sopts, opts, res)
      call check(error, res%err%has_error() .and. .not. allocated(res%omega) .and. &
                 index(res%err%get_message(), words) > 0, "expected '"//words//"', got: "//res%err%get_message())
   end subroutine expect

   subroutine test_refusals(error)
      type(error_type), allocatable, intent(out) :: error
      type(molecule_t) :: mol
      type(trc_scf_options_t) :: s
      type(trc_tddft_run_options_t) :: o
      type(trc_tddft_run_result_t) :: res

      call molecule_build(mol, "nh2.xyz", "basis_sets/sto-3g.json", .false., "hf", 1, error)
      if (.not. allocated(error)) then
         o%spin = TDDFT_SPIN_TRIPLET
         call expect(error, mol, o, mol%sopts, "closed-shell restricted reference")
      end if
      if (.not. allocated(error)) then
         o%spin = TDDFT_SPIN_BOTH
         call expect(error, mol, o, mol%sopts, "closed-shell restricted reference")
      end if
      if (.not. allocated(error)) then
         o%spin = TDDFT_SPIN_FLIP
         o%tda = .false.
         call expect(error, mol, o, mol%sopts, "Tamm-Dancoff approximation only")
      end if
      o = trc_tddft_run_options_t()
      if (.not. allocated(error)) then
         s = mol%sopts
         s%df = .true.
         call expect(error, mol, o, s, "not implemented over a density-fitted")
         o%spin = TDDFT_SPIN_FLIP
         if (.not. allocated(error)) call expect(error, mol, o, s, "not implemented over a density-fitted")
         o%spin = TDDFT_SPIN_SINGLET
      end if
      if (.not. allocated(error)) then
         s = mol%sopts
         s%frac_occ = .true.
         call expect(error, mol, o, s, "fractional occupations")
      end if
      if (.not. allocated(error)) then
         s = mol%sopts
         s%pcm_model = "cpcm"
         call expect(error, mol, o, s, "continuum solvent")
      end if
      if (.not. allocated(error)) then
         s = mol%sopts
         s%functional = "r2scan"
         call expect(error, mol, o, s, "meta-GGA")
      end if
      if (.not. allocated(error)) then
         s%functional = "wb97x"
         call expect(error, mol, o, s, "range-separated")
      end if
      if (.not. allocated(error)) then
         s%functional = "b2plyp"
         call expect(error, mol, o, s, "double hybrids")
      end if
      if (.not. allocated(error)) then
         call solve(mol, TDDFT_SPIN_SINGLET, .true., 2, res)
         call trc_tddft_run_gradient(mol%bas, mol%la, mol%scf, mol%na, mol%sopts, o, res)
         call check(error, .not. allocated(res%grad) .and. index(res%err%get_message(), "restricted reference") > 0, &
                    "the gradient was not refused: "//res%err%get_message())
      end if
      if (.not. allocated(error)) then
         ! The beta count says a closed shell: nothing to flip.
         mol%nb = mol%na
         o%spin = TDDFT_SPIN_FLIP
         call expect(error, mol, o, mol%sopts, "more alpha than beta electrons")
      end if
      call molecule_release(mol)
   end subroutine test_refusals

   subroutine test_release(error)
      type(error_type), allocatable, intent(out) :: error
      call molecule_release(fx%mol)
      fx%solved = .false.
      call check(error, .not. fx%mol%ready, "released")
   end subroutine test_release

end module check_tddft_open_suite

program check_tddft_open
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite
   use check_tddft_open_suite, only: collect_check_tddft_open, xyz_arg, basis_arg, molname_arg, bastag_arg, &
                                     space_arg, funcname_arg, unpaired_arg, probe_arg, mode_arg
   implicit none
   character(len=16) :: word
   integer :: stat

   if (command_argument_count() >= 1) call get_command_argument(1, xyz_arg)
   if (command_argument_count() >= 2) call get_command_argument(2, basis_arg)
   if (command_argument_count() >= 3) call get_command_argument(3, molname_arg)
   if (command_argument_count() >= 4) call get_command_argument(4, bastag_arg)
   if (command_argument_count() >= 5) call get_command_argument(5, space_arg)
   if (command_argument_count() >= 6) call get_command_argument(6, funcname_arg)
   if (command_argument_count() >= 7) then
      call get_command_argument(7, word)
      read (word, *) unpaired_arg
   end if
   if (command_argument_count() >= 8) call get_command_argument(8, probe_arg)
   if (command_argument_count() >= 9) call get_command_argument(9, mode_arg)
   stat = 0
   call run_testsuite(collect_check_tddft_open, error_unit, stat, parallel=.false.)
   if (stat > 0) then
      write (error_unit, "(i0, a)") stat, " test(s) failed"
      error stop 1
   end if
end program check_tddft_open
