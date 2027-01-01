submodule (trc_run) trc_run_fragment
   !! The CLI side of the effective fragment potential (`--make-efp`, `--make-efp-*`): the options, what the method refuses
   !! before any work, the call into the library, the report and the `"makefp"` object of `--json` (bodies of `trc_run`).
   !! trc_run_efp_file.F90 writes the potential file.
   use json_module, only: json_core, json_value
   use pic_strings, only: to_string
   use trc_app, only: app_element_symbol
   use trc_capi, only: trc_set_makefp, trc_set_makefp_response, trc_set_makefp_multipoles, trc_run_makefp, &
                       trc_set_makefp_shift, &
                       trc_makefp_dimensions, trc_makefp_points, trc_makefp_multipoles, &
                       trc_makefp_screening, trc_makefp_orbitals, trc_makefp_polarizabilities, &
                       trc_makefp_quadrupole_tensors, trc_mo_coefficients, trc_mo_energies
   use trc_dma, only: DMA_DIFFUSE_SWITCH
   implicit none

   ! An option as the user met it: the flag, and the TOML key that gives the same setting.
   character(len=*), parameter :: N_DISPERSION = "--make-efp-dispersion ([makefp] dispersion)"
   character(len=*), parameter :: N_VDW = "--make-efp-vdw-scale ([makefp] vdw_scale)"
   character(len=*), parameter :: N_SWEEPS = "--make-efp-screen-sweeps ([makefp] screen_sweeps)"
   character(len=*), parameter :: N_MEMORY = "--make-efp-memory ([makefp] memory)"
   character(len=*), parameter :: N_SOLVER = "--make-efp-solver ([makefp] solver)"
   character(len=*), parameter :: N_TOLERANCE = "--make-efp-tolerance ([makefp] tolerance)"
   character(len=*), parameter :: N_ITERATIONS = "--make-efp-iterations ([makefp] max_iterations)"
   character(len=*), parameter :: N_SHIFT = "--make-efp-shift ([makefp] shift)"
   character(len=*), parameter :: N_MULTIPOLES = "--make-efp-multipoles ([makefp] multipoles)"
   character(len=*), parameter :: SOLVERS(0:2) = [character(len=9) :: "auto", "dense", "iterative"]
   ! In the order of trc_set_makefp_response's numbers

contains

   subroutine die_options_alone(r)
      !! The refusal of `--make-efp-*` options given without `--make-efp`, in a routine of its own (see trc_run_cc.F90's
      !! `die_options_alone` for why a first `run_die` call lives apart).
      type(run_t), intent(in) :: r

      call run_die(r, "the --make-efp-* options (the [makefp] table) need --make-efp ([makefp] enabled = true)")
   end subroutine die_options_alone

   subroutine parse_values(r)
      !! The options, each checked as it is read.
      type(run_t), intent(inout) :: r
      character(len=:), allocatable :: sval

      if (r%cli%is_set("make-efp-dispersion")) then
         call r%cli%get("make-efp-dispersion", sval, r%err)
         call run_check(r, N_DISPERSION)
         sval = run_to_lower_alloc(trim(sval))
         if (sval == "all") then
            r%makefp_quadrupole = .true.
         else if (sval == "dipole") then
            r%makefp_quadrupole = .false.
         else
            call run_die(r, N_DISPERSION//" must be all or dipole, got '"//sval//"'")
         end if
      end if
      if (r%cli%is_set("make-efp-vdw-scale")) then
         call r%cli%get("make-efp-vdw-scale", r%makefp_vdw, r%err)
         call run_check(r, N_VDW)
         if (.not. (r%makefp_vdw > 0.0_dp .and. r%makefp_vdw <= 100.0_dp)) call run_die(r, N_VDW//" must be positive "// &
                                                                                   "and at most 100")
      end if
      if (r%cli%is_set("make-efp-screen-sweeps")) then
         call r%cli%get("make-efp-screen-sweeps", r%makefp_sweeps, r%err)
         call run_check(r, N_SWEEPS)
         if (r%makefp_sweeps < 1) call run_die(r, N_SWEEPS//" must be at least 1")
      end if
      if (r%cli%is_set("make-efp-memory")) then
         call r%cli%get("make-efp-memory", r%makefp_memory, r%err)
         call run_check(r, N_MEMORY)
         if (.not. (r%makefp_memory > 0.0_dp .and. r%makefp_memory <= 1.0e6_dp)) call run_die(r, N_MEMORY//" must be "// &
                                                                                        "positive and at most 1e6 GiB")
      end if
      if (r%cli%is_set("make-efp-solver")) then
         call r%cli%get("make-efp-solver", sval, r%err)
         call run_check(r, N_SOLVER)
         sval = run_to_lower_alloc(trim(sval))
         r%makefp_solver = findloc(SOLVERS == sval, .true., dim=1) - 1
         if (r%makefp_solver < 0) call run_die(r, N_SOLVER//" must be auto, dense or iterative, got '"//sval//"'")
      end if
      if (r%cli%is_set("make-efp-multipoles")) then
         call r%cli%get("make-efp-multipoles", sval, r%err)
         call run_check(r, N_MULTIPOLES)
         sval = run_to_lower_alloc(trim(sval))
         if (sval == "split") then
            r%makefp_diffuse_switch = DMA_DIFFUSE_SWITCH
         else if (sval /= "nearest") then
            call run_die(r, N_MULTIPOLES//" must be nearest or split, got '"//sval//"'")
         end if
      end if
      if (r%cli%is_set("make-efp-shift")) then
         call r%cli%get("make-efp-shift", sval, r%err)
         call run_check(r, N_SHIFT)
         sval = run_to_lower_alloc(trim(sval))
         r%makefp_exact_shift = sval == "exact"
         if (sval /= "exact" .and. sval /= "gamess") then
            call run_die(r, N_SHIFT//" must be gamess or exact, got '"//sval//"'")
         end if
      end if
      if (r%cli%is_set("make-efp-tolerance")) then
         call r%cli%get("make-efp-tolerance", r%makefp_tolerance, r%err)
         call run_check(r, N_TOLERANCE)
         if (.not. (r%makefp_tolerance > 0.0_dp .and. r%makefp_tolerance < 1.0_dp)) call run_die(r, N_TOLERANCE//" must "// &
                                                                                         "be between 0 and 1")
      end if
      if (r%cli%is_set("make-efp-iterations")) then
         call r%cli%get("make-efp-iterations", r%makefp_iterations, r%err)
         call run_check(r, N_ITERATIONS)
         if (r%makefp_iterations < 1) call run_die(r, N_ITERATIONS//" must be at least 1")
      end if
   end subroutine parse_values

   function combination_refusal(r) result(why)
      !! What the method cannot be combined with, from the command line alone, or an empty string.
      type(run_t), intent(in) :: r
      character(len=:), allocatable :: why

      why = ""
      if (len(r%func) > 0) then
         why = "needs a Hartree-Fock reference; the Kohn-Sham response of --func "//r%func//" is not implemented"
      else if (r%uhf /= 0) then
         why = "needs a closed shell; this molecule has "//to_string(r%uhf)//" unpaired electrons (check --charge)"
      else if (len(r%pcm) > 0) then
         why = "a fragment potential is the isolated molecule's: it cannot be combined with --pcm"
      else if (r%rimp2) then
         why = "cannot be combined with --rimp2: the potential is made from the Hartree-Fock reference"
      else if (r%cc) then
         why = "cannot be combined with --riccsd or --riccsd-t: the potential is made from the Hartree-Fock reference"
      else if (r%tddft) then
         why = "cannot be combined with --tddft"
      else if (r%opt) then
         why = "cannot be combined with --opt: optimise first, then run --make-efp on the optimised geometry"
      else if (r%nranks > 1) then
         why = "the response path is not rank-split; run it on a single rank"
      else if (r%df .and. r%cli%is_set("restart")) then
         why = "a density-fitted SCF read with --restart has no fit to make the response from: run the SCF"
      end if
   end function combination_refusal

   module subroutine run_makefp_parse(r)
      type(run_t), intent(inout) :: r
      character(len=:), allocatable :: why
      logical :: any_option

      r%makefp = r%cli%is_set("make-efp")
      any_option = r%cli%is_set("make-efp-dispersion") .or. r%cli%is_set("make-efp-vdw-scale") .or. &
                   r%cli%is_set("make-efp-screen-sweeps") .or. r%cli%is_set("make-efp-memory") .or. &
                   r%cli%is_set("make-efp-file") .or. r%cli%is_set("make-efp-solver") .or. &
                   r%cli%is_set("make-efp-tolerance") .or. r%cli%is_set("make-efp-iterations") .or. &
                   r%cli%is_set("make-efp-multipoles") .or. r%cli%is_set("make-efp-shift")
      if (.not. r%makefp) then
         if (any_option) call die_options_alone(r)
         return
      end if
      call parse_values(r)
      why = combination_refusal(r)
      if (len(why) > 0) call run_die(r, "--make-efp: "//why, RUN_CODE_UNSUPPORTED)
      call run_makefp_file(r)
   end subroutine run_makefp_parse

   module subroutine run_makefp_configure(r)
      type(run_t), intent(in) :: r

      call run_api(r, trc_set_makefp(r%h, -1_c_int, merge(1_c_int, 0_c_int, r%makefp_quadrupole), &
                                     real(r%makefp_vdw, c_double), int(r%makefp_sweeps, c_int), &
                                     real(r%makefp_memory*1024.0_dp, c_double)))
      call run_api(r, trc_set_makefp_response(r%h, int(r%makefp_solver, c_int), real(r%makefp_tolerance, c_double), &
                                              int(r%makefp_iterations, c_int)))
      call run_api(r, trc_set_makefp_shift(r%h, merge(1_c_int, 0_c_int, r%makefp_exact_shift)))
      call run_api(r, trc_set_makefp_multipoles(r%h, real(r%makefp_diffuse_switch, c_double)))
   end subroutine run_makefp_configure

   module subroutine run_makefp_execute(r)
      type(run_t), intent(inout) :: r
      integer(c_int) :: npoint, nlmo, ncore, nocc, nao, nfreq, quadrupole
      integer(c_int) :: flags(2)
      integer :: tensors

      call run_api(r, trc_run_makefp(r%h))
      call run_api(r, trc_makefp_dimensions(r%h, npoint, nlmo, ncore, nocc, nao, nfreq, quadrupole))
      associate (fp => r%fp)
         fp%npoint = int(npoint)
         fp%nlmo = int(nlmo)
         fp%ncore = int(ncore)
         fp%nocc = int(nocc)
         fp%nao = int(nao)
         fp%nfreq = int(nfreq)
         allocate (fp%points(3*npoint), fp%atoms(2*npoint), fp%mass(npoint), fp%nuclear(npoint))
         call run_api(r, trc_makefp_points(r%h, npoint, fp%points, fp%atoms, fp%mass, fp%nuclear))
         allocate (fp%electronic(npoint), fp%dipole(3*npoint), fp%quadrupole(6*npoint), fp%octupole(10*npoint))
         call run_api(r, trc_makefp_multipoles(r%h, npoint, fp%electronic, fp%dipole, fp%quadrupole, fp%octupole))
         allocate (fp%screen2(npoint), fp%screen(npoint))
         call run_api(r, trc_makefp_screening(r%h, npoint, fp%screen2, fp%screen, fp%rms, flags))
         fp%fit_converged = flags /= 0
         allocate (fp%centroid(3*nlmo), fp%orbitals(nao*nlmo), fp%fock(nlmo*nlmo))
         call run_api(r, trc_makefp_orbitals(r%h, nao, nlmo, fp%centroid, fp%orbitals, fp%fock))
         allocate (fp%frequency(nfreq), fp%weight(nfreq), fp%static_pol(9*nlmo), fp%dynamic_pol(9*nlmo*nfreq))
         call run_api(r, trc_makefp_polarizabilities(r%h, nlmo, nfreq, fp%frequency, fp%weight, fp%static_pol, &
                                                     fp%dynamic_pol))
         if (quadrupole /= 0) then
            tensors = fp%nlmo*fp%nfreq
            allocate (fp%dipquad(27*tensors), fp%quadquad(81*tensors))
            call run_api(r, trc_makefp_quadrupole_tensors(r%h, nlmo, nfreq, fp%dipquad, fp%quadquad))
         end if
         allocate (fp%canonical(nao*nao), fp%canonical_energy(nao))
         call run_api(r, trc_mo_coefficients(r%h, fp%canonical))
         call run_api(r, trc_mo_energies(r%h, fp%canonical_energy))
      end associate
      r%makefp_ran = .true.
   end subroutine run_makefp_execute

   function point_label(r, k) result(text)
      !! Expansion point `k` as the report names it: "O1" for an atom, "O1-H2" for a bond midpoint.
      type(run_t), intent(in) :: r
      integer, intent(in) :: k
      character(len=:), allocatable :: text
      integer :: i, j
      i = int(r%fp%atoms(2*k - 1))
      j = int(r%fp%atoms(2*k))
      text = trim(adjustl(app_element_symbol(r%z(i))))//to_string(i)
      if (j > 0) text = trim(adjustl(app_element_symbol(r%z(j))))//to_string(j)//"-"//text
   end function point_label

   module subroutine run_makefp_summary(r)
      type(run_t), intent(in) :: r
      character(len=160) :: line
      character(len=12) :: name
      character(len=*), parameter :: RULE = "   "//repeat("-", 82)
      real(dp) :: iso
      integer :: k

      associate (fp => r%fp)
         call global_logger%info("")
         call global_logger%info("   effective fragment potential: "//to_string(fp%npoint)//" expansion points, "// &
                                 to_string(fp%nlmo)//" localised orbitals ("//to_string(fp%ncore)//" core left out), "// &
                                 to_string(fp%nfreq)//" imaginary frequencies")
         call global_logger%info(RULE)
         call global_logger%info("   point           electrons     charge     |dipole| (au)     SCREEN2 (1/a0)   "// &
                                 "SCREEN (1/a0^2)")
         do k = 1, fp%npoint
            name = point_label(r, k)
            write (line, "(3x,a12,f13.6,f11.6,f18.6,f19.6,f18.6)") name, -fp%electronic(k), &
               fp%electronic(k) + fp%nuclear(k), norm2(fp%dipole(3*k - 2:3*k)), fp%screen2(k), fp%screen(k)
            call global_logger%info(trim(line))
         end do
         call global_logger%info(RULE)
         call global_logger%info("   orbital     centroid (a0)                          <F> (Eh)     static polarizability (a0^3)")
         iso = 0.0_dp
         do k = 1, fp%nlmo
            iso = iso + trace(k)
            write (line, "(3x,i7,3f13.6,f14.6,f21.6)") k, fp%centroid(3*k - 2:3*k), fp%fock((k - 1)*fp%nlmo + k), trace(k)
            call global_logger%info(trim(line))
         end do
         write (line, "(3x,a,f34.6)") "sum over the localised orbitals (isotropic)", iso
         call global_logger%info(trim(line))
         write (line, "(3x,a,f10.4,a,f10.4,a)") "screening misfit (kcal/mol per unit charge): SCREEN2 ", fp%rms(1), ", SCREEN ", &
            fp%rms(2), ""
         call global_logger%info(trim(line))
         call global_logger%info(RULE)
         call global_logger%info("   potential file: "//r%makefp_file)
      end associate

   contains

      pure function trace(j) result(value)
         !! A third of the trace of orbital `j`'s static polarizability
         integer, intent(in) :: j
         real(dp) :: value
         integer :: first
         first = 9*(j - 1)
         value = (r%fp%static_pol(first + 1) + r%fp%static_pol(first + 5) + r%fp%static_pol(first + 9))/3.0_dp
      end function trace

   end subroutine run_makefp_summary

   module subroutine run_makefp_json(json, root, r)
      type(json_core), intent(inout) :: json
      type(json_value), pointer, intent(in) :: root
      type(run_t), intent(in) :: r
      type(json_value), pointer :: obj, part, labels
      integer :: k

      call json%create_object(obj, "makefp")
      associate (fp => r%fp)
         call json%add(obj, "expansion points", fp%npoint)
         call json%add(obj, "localised orbitals", fp%nlmo)
         call json%add(obj, "core orbitals", fp%ncore)
         call json%add(obj, "occupied orbitals", fp%nocc)
         call json%add(obj, "basis functions", fp%nao)
         call json%add(obj, "frequencies", fp%nfreq)

         call json%create_object(part, "multipoles")
         call json%create_array(labels, "labels")
         do k = 1, fp%npoint
            call json%add(labels, "", point_label(r, k))
         end do
         call json%add(part, labels)
         call json%add(part, "atoms", fp%atoms)
         call json%add(part, "points", fp%points)
         call json%add(part, "masses", fp%mass)
         call json%add(part, "nuclear charges", fp%nuclear)
         call json%add(part, "electronic charges", fp%electronic)
         call json%add(part, "dipoles", fp%dipole)
         call json%add(part, "quadrupoles", fp%quadrupole)
         call json%add(part, "octupoles", fp%octupole)
         call json%add(obj, part)

         call json%create_object(part, "screening")
         call json%add(part, "screen2", fp%screen2)
         call json%add(part, "screen", fp%screen)
         call json%add(part, "rms", fp%rms)
         call json%add(part, "converged", fp%fit_converged)
         call json%add(obj, part)

         call json%create_object(part, "orbitals")
         call json%add(part, "centroids", fp%centroid)
         call json%add(part, "coefficients", fp%orbitals)
         call json%add(part, "fock matrix", fp%fock)
         call json%add(part, "canonical coefficients", fp%canonical)
         call json%add(part, "canonical energies", fp%canonical_energy)
         call json%add(obj, part)

         call json%create_object(part, "polarizabilities")
         call json%add(part, "static", fp%static_pol)
         call json%add(part, "imaginary frequencies", fp%frequency)
         call json%add(part, "weights", fp%weight)
         call json%add(part, "dynamic", fp%dynamic_pol)
         if (allocated(fp%quadquad)) then
            call json%add(part, "dipole quadrupole", fp%dipquad)
            call json%add(part, "quadrupole quadrupole", fp%quadquad)
         end if
         call json%add(obj, part)
      end associate
      call json%add(root, obj)
   end subroutine run_makefp_json

end submodule trc_run_fragment
