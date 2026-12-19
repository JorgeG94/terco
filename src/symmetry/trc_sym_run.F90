module trc_sym_run
   !! The user-facing side of symmetry: what a run asks for (`off`, `auto` or a named
   !! group), which group that means for a detected geometry, and the per-irrep
   !! occupations a user can fix. Detection, the SO basis and the SCF live in
   !! `trc_sym_geom`, `trc_sym_ao` and `trc_sym_scf`. This module only decides and
   !! parses, so the CLI, the Fortran API and the C ABI share one set of rules.
   !!
   !! `off` never reaches the symmetry code, and is the default for a fresh C-ABI context
   !! and a CLI run without `--symmetry`. `auto` uses the largest enabled subgroup of the
   !! detected group. `on` and `auto` are lenient: results are reported in the user's
   !! frame, and a path the symmetric SCF does not support falls back to C1. A named group
   !! is strict: standard frame, and unsupported paths are refused. The Fortran
   !! `trc_scf_run` has no default: `sym` is absent unless passed. A named group must be
   !! the detected group or one of its subgroups, and must be enabled in this build
   !! (`SYM_GROUP_ENABLED`). `C1` is always allowed.
   !!
   !! Irrep occupations are electrons per irrep, in pyscf's `irrep_nelec` style:
   !! "A'=6,A""=2" for restricted (even counts), "A'=4/3,A""=1/1" for unrestricted
   !! (alpha/beta). Unlisted irreps hold no electrons. Typos are reported with the valid
   !! irrep names of the group in use.
   use pic_types, only: dp
   use pic_ascii, only: to_lower
   use pic_strings, only: to_string
   use trc_error, only: error_t, ERROR_VALIDATION
   use trc_sym_group, only: trc_sym_group_t, sym_group_from_name, SYM_NGROUPS, sym_group_names
   use trc_sym_geom, only: trc_sym_geom_t, SYM_GROUP_ENABLED, SYM_DEFAULT_TOL
   implicit none
   private

   public :: trc_sym_request_t, SYM_OFF, SYM_AUTO, SYM_EXPLICIT
   public :: SYM_SKEL_AUTO, SYM_SKEL_ON, SYM_SKEL_OFF
   public :: sym_run_parse_request, sym_run_choose_group, sym_run_is_subgroup, sym_run_request_text
   public :: sym_run_parse_irrep_nelec, sym_run_aufbau_matches, sym_run_fixed_occupation, sym_run_occupied_counts
   public :: sym_run_skeleton_mode, sym_run_skeleton_size_rule, SYM_SKEL_MIN_ORBIT, sym_run_skeleton_request

   integer, parameter :: SYM_OFF = 0       !! no symmetry
   integer, parameter :: SYM_AUTO = 1      !! the detected group, capped to what is enabled
   integer, parameter :: SYM_EXPLICIT = 2  !! a named group

   integer, parameter :: SYM_SKEL_AUTO = 0  !! the skeleton Fock build where `sym_run_skeleton_size_rule` says it pays
   integer, parameter :: SYM_SKEL_ON = 1    !! the skeleton Fock build whatever the rule says
   integer, parameter :: SYM_SKEL_OFF = 2   !! never the skeleton Fock build: the full build, then symmetrize

   integer, parameter :: SYM_SKEL_MIN_ORBIT = 2
      !! The threshold of `sym_run_skeleton_size_rule`: the smallest mean atom
      !! orbit size (atoms per symmetry-inequivalent atom) at which the
      !! skeleton Fock build is used. Provisional: measured only on either side
      !! (SF6 at 1.75 loses, benzene at 3.00 wins); see that routine.

   type :: trc_sym_request_t
      !! What the user asked for.
      integer :: mode = SYM_OFF
      character(len=3) :: group = "C1"  !! canonical name, with `SYM_EXPLICIT`
      real(dp) :: tol = SYM_DEFAULT_TOL  !! geometry tolerance, Bohr
      character(len=:), allocatable :: irrep_nelec  !! electrons per irrep, unparsed; absent = aufbau
      integer :: skeleton = SYM_SKEL_AUTO
      !! Whether the Fock build is the skeleton one (trc_sym_scf_t%skeleton):
      !! SYM_SKEL_AUTO leaves it to `sym_run_skeleton_size_rule`, SYM_SKEL_ON and
      !! SYM_SKEL_OFF force it either way.
      logical :: lenient = .false.
      !! An `on`/`auto` request: results reported in the caller's input frame,
      !! and a path the symmetric SCF cannot take runs in C1 with one log line.
      !! An explicit group (or fixed irrep occupations) is strict: standard
      !! frame, and those paths are refused.
   end type trc_sym_request_t

contains

   pure function sym_run_request_text(req) result(text)
      !! The request as the user wrote it: "off", "auto", "default" or the group name.
      type(trc_sym_request_t), intent(in) :: req
      character(len=:), allocatable :: text
      select case (req%mode)
      case (SYM_AUTO)
         text = "auto"
      case (SYM_EXPLICIT)
         text = trim(req%group)
      case default
         text = "off"
      end select
   end function sym_run_request_text

   subroutine sym_run_parse_request(text, req, error)
      !! `off`, `on`/`auto`, `default` (= off) or a group name (any case) into
      !! `req%mode`/`req%group`/`req%lenient`. Leaves `req%tol` and
      !! `req%irrep_nelec` alone.
      character(len=*), intent(in) :: text
      type(trc_sym_request_t), intent(inout) :: req
      type(error_t), intent(out) :: error
      type(trc_sym_group_t) :: g
      character(len=:), allocatable :: t

      t = to_lower(trim(adjustl(text)))
      req%lenient = .false.
      select case (t)
      case ("off", "none", "", "default")
         ! Symmetry is opt-in: the default request is off.
         req%mode = SYM_OFF
         req%group = "C1"
      case ("on", "auto")
         req%mode = SYM_AUTO
         req%group = "C1"
         req%lenient = .true.
      case default
         g = sym_group_from_name(t, error)
         if (error%has_error()) then
            call error%set(ERROR_VALIDATION, "symmetry must be off, on/auto or a point group (D2h, C2h, C2v, D2, Cs, Ci, "// &
                           "C2, C1), got '"//trim(adjustl(text))//"'")
            return
         end if
         req%mode = SYM_EXPLICIT
         req%group = g%name
      end select
   end subroutine sym_run_parse_request

   pure logical function sym_run_is_subgroup(sub, group) result(ok)
      !! Whether the group called `sub` is `group` or a subgroup of it, among
      !! the Abelian subgroups of D2h.
      character(len=*), intent(in) :: sub, group
      character(len=3) :: s
      s = trim(sub)
      select case (trim(group))
      case ("D2h")
         ok = any(s == sym_group_names)
      case ("C2h")
         ok = any(s == ["C2h", "Cs ", "Ci ", "C2 ", "C1 "])
      case ("C2v")
         ok = any(s == ["C2v", "Cs ", "C2 ", "C1 "])
      case ("D2")
         ok = any(s == ["D2 ", "C2 ", "C1 "])
      case ("Cs", "Ci", "C2")
         ok = s == trim(group) .or. s == "C1"
      case default
         ok = s == "C1"
      end select
   end function sym_run_is_subgroup

   pure logical function group_enabled(name) result(on)
      character(len=*), intent(in) :: name
      integer :: ig
      on = .false.
      do ig = 1, SYM_NGROUPS
         if (trim(sym_group_names(ig)) == trim(name)) on = SYM_GROUP_ENABLED(ig)
      end do
   end function group_enabled

   function sym_run_choose_group(req, geom, error) result(name)
      !! The group to run in, for the geometry `geom` that `sym_geom_detect` found:
      !! the reported group for `auto`, the requested one otherwise (after the
      !! subgroup and support checks). "C1" means no symmetry in the SCF.
      type(trc_sym_request_t), intent(in) :: req
      type(trc_sym_geom_t), intent(in) :: geom
      type(error_t), intent(out) :: error
      character(len=3) :: name
      character(len=:), allocatable :: why

      name = "C1"
      select case (req%mode)
      case (SYM_AUTO)
         name = geom%group%name
      case (SYM_EXPLICIT)
         if (.not. sym_run_is_subgroup(req%group, geom%detected)) then
            why = ""
            if (geom%degenerate) why = " (a symmetric or spherical top, linear molecule or atom: requested "// &
                                       "subgroups of these are not supported, use symmetry = auto)"
            call error%set(ERROR_VALIDATION, "symmetry "//trim(req%group)//": the molecule's point group is "// &
                           trim(geom%detected)//trim(why)//", and "//trim(req%group)// &
                           " is not that group or one of its subgroups; use symmetry = auto or a subgroup")
            return
         end if
         if (.not. group_enabled(req%group)) then
            call error%set(ERROR_VALIDATION, "symmetry "//trim(req%group)//" is not yet supported (the molecule is "// &
                           trim(geom%detected)//"; supported so far: "//enabled_list()//"; symmetry = auto uses the "// &
                           "largest supported subgroup)")
            return
         end if
         name = req%group
         ! `sym_geom_detect(..., requested=req%group)` reports a requested subgroup that has a
         ! frame rule in `trc_sym_geom`. A requested group that it did not report
         ! (no rule for this pair yet) can only be C1, which runs without symmetry.
         if (name /= geom%group%name .and. name /= "C1") then
            call error%set(ERROR_VALIDATION, "symmetry "//trim(req%group)//" cannot be used for this molecule "// &
                           "(the molecule is "//trim(geom%detected)//", the group found is "// &
                           trim(geom%group%name)//", and no frame is defined for "//trim(req%group)// &
                           " as a subgroup of "//trim(geom%detected)//"; pass the request to sym_geom_detect)")
         end if
      case default
         name = "C1"
      end select
   end function sym_run_choose_group

   subroutine sym_run_parse_irrep_nelec(text, group, nspin, nocc, error)
      !! `text` ("A'=6,A\"=2", or "A'=4/3,A\"=1/1" with two spin channels)
      !! into the orbitals per irrep and spin, `nocc(nirrep, nspin)`. Irreps
      !! that are not listed get 0.
      character(len=*), intent(in) :: text
      type(trc_sym_group_t), intent(in) :: group
      integer, intent(in) :: nspin
      integer, allocatable, intent(out) :: nocc(:, :)
      type(error_t), intent(out) :: error
      integer :: start, comma, eq, slash, ir, s, ios, na, nb, n
      logical, allocatable :: seen(:)
      character(len=:), allocatable :: item, label, rhs

      allocate (nocc(group%order, nspin), seen(group%order))
      nocc = 0
      seen = .false.
      start = 1
      do while (start <= len(text))
         comma = index(text(start:), ",")
         if (comma == 0) then
            item = trim(adjustl(text(start:)))
            start = len(text) + 1
         else
            item = trim(adjustl(text(start:start + comma - 2)))
            start = start + comma
         end if
         if (len(item) == 0) cycle
         eq = index(item, "=")
         if (eq < 2) then
            call error%set(ERROR_VALIDATION, "irrep_nelec: '"//item//"' is not LABEL=ELECTRONS")
            return
         end if
         label = trim(adjustl(item(1:eq - 1)))
         rhs = trim(adjustl(item(eq + 1:)))
         ir = 0
         do s = 1, group%order
            if (to_lower(trim(group%irrep_names(s))) == to_lower(label)) ir = s
         end do
         if (ir == 0) then
            call error%set(ERROR_VALIDATION, "irrep_nelec: '"//label//"' is not an irrep of "//trim(group%name)// &
                           " (the irreps are "//names_list(group)//")")
            return
         end if
         if (seen(ir)) then
            call error%set(ERROR_VALIDATION, "irrep_nelec: irrep "//label//" is given twice")
            return
         end if
         seen(ir) = .true.
         slash = index(rhs, "/")
         if (nspin == 1) then
            if (slash > 0) then
               call error%set(ERROR_VALIDATION, "irrep_nelec: a restricted run takes one electron count per irrep "// &
                              "(A'=6), not alpha/beta ('"//item//"')")
               return
            end if
            read (rhs, *, iostat=ios) n
            if (ios /= 0 .or. n < 0 .or. mod(n, 2) /= 0) then
               call error%set(ERROR_VALIDATION, "irrep_nelec: '"//item//"' must be a non-negative even number of "// &
                              "electrons in a restricted run")
               return
            end if
            nocc(ir, 1) = n/2
         else
            if (slash < 2) then
               call error%set(ERROR_VALIDATION, "irrep_nelec: an unrestricted run takes alpha/beta electrons per "// &
                              "irrep (A'=4/3), got '"//item//"'")
               return
            end if
            read (rhs(1:slash - 1), *, iostat=ios) na
            if (ios == 0) read (rhs(slash + 1:), *, iostat=ios) nb
            if (ios /= 0 .or. na < 0 .or. nb < 0) then
               call error%set(ERROR_VALIDATION, "irrep_nelec: '"//item//"' must be non-negative alpha/beta counts")
               return
            end if
            nocc(ir, 1) = na
            nocc(ir, 2) = nb
         end if
      end do
   end subroutine sym_run_parse_irrep_nelec

   function enabled_list() result(text)
      !! The enabled groups (`SYM_GROUP_ENABLED`), comma separated, for messages.
      character(len=:), allocatable :: text
      integer :: ig
      text = "C1"
      do ig = SYM_NGROUPS - 1, 1, -1
         if (SYM_GROUP_ENABLED(ig)) text = text//", "//trim(sym_group_names(ig))
      end do
   end function enabled_list

   function names_list(group) result(text)
      type(trc_sym_group_t), intent(in) :: group
      character(len=:), allocatable :: text
      integer :: i
      text = ""
      do i = 1, group%order
         if (i > 1) text = text//", "
         text = text//trim(group%irrep_names(i))
      end do
   end function names_list

   pure logical function sym_run_aufbau_matches(mo_irrep, nocc, irrep_nocc) result(ok)
      !! Whether fixed occupations `irrep_nocc(nirrep, nspin)` are the aufbau
      !! ones of the orbitals labelled `mo_irrep(nmo, nspin)`: the lowest
      !! `nocc(s)` orbitals then hold exactly `irrep_nocc(:, s)` per irrep.
      !! The gradient rebuilds its density from the first `nocc` orbitals, so
      !! it is right only when this is true.
      integer, intent(in) :: mo_irrep(:, :), nocc(:), irrep_nocc(:, :)
      integer :: s, ir
      ok = .true.
      do s = 1, size(nocc)
         do ir = 1, size(irrep_nocc, 1)
            if (count(mo_irrep(1:nocc(s), s) == ir) /= irrep_nocc(ir, s)) ok = .false.
         end do
      end do
   end function sym_run_aufbau_matches

   pure function sym_run_fixed_occupation(mo_irrep, irrep_nocc) result(occupied)
      !! Which of the orbitals of one spin (labels `mo_irrep(nmo)`, in energy
      !! order) are occupied when each irrep holds its lowest `irrep_nocc(ir)`.
      integer, intent(in) :: mo_irrep(:), irrep_nocc(:)
      logical :: occupied(size(mo_irrep))
      integer :: m, ir
      integer :: seen(size(irrep_nocc))
      seen = 0
      do m = 1, size(mo_irrep)
         ir = mo_irrep(m)
         occupied(m) = .false.
         if (ir < 1) cycle
         seen(ir) = seen(ir) + 1
         occupied(m) = seen(ir) <= irrep_nocc(ir)
      end do
   end function sym_run_fixed_occupation

   pure function sym_run_occupied_counts(mo_irrep, occupied, nirrep) result(counts)
      !! Occupied orbitals per irrep, from the labels and an occupation mask.
      integer, intent(in) :: mo_irrep(:)
      integer, intent(in) :: nirrep
      logical, intent(in) :: occupied(:)
      integer :: counts(nirrep)
      integer :: ir
      do ir = 1, nirrep
         counts(ir) = count(occupied .and. mo_irrep == ir)
      end do
   end function sym_run_occupied_counts

   pure integer function sym_run_skeleton_request(on) result(mode)
      !! The request of trc_set_symmetry_skeleton's `on`: -1 the size rule
      !! (SYM_SKEL_AUTO, also the default), 0 off, 1 on; -1 for any other
      !! value, which the caller refuses (-1 is no SYM_SKEL_* mode).
      integer, intent(in) :: on
      select case (on)
      case (-1)
         mode = SYM_SKEL_AUTO
      case (0)
         mode = SYM_SKEL_OFF
      case (1)
         mode = SYM_SKEL_ON
      case default
         mode = -1
      end select
   end function sym_run_skeleton_request

   integer function sym_run_skeleton_mode(request) result(mode)
      !! The skeleton Fock build's mode in force: `request`
      !! (`trc_sym_request_t%skeleton`, i.e. what the user asked for), unless
      !! TRC_SYM_SKELETON names one. TRC_SYM_SKELETON=1 forces the skeleton
      !! build on and 0 forces it off, so both sides of
      !! `sym_run_skeleton_size_rule` stay measurable from one binary without
      !! rebuilding; `auto` puts the rule back in charge. This mirrors TRC_MDJ
      !! over the J engine's own size rule (trc_eri's mdj_requested).
      integer, intent(in) :: request
      character(len=8) :: e
      mode = request
      e = " "
      call get_environment_variable("TRC_SYM_SKELETON", e)
      select case (trim(e))
      case ("1", "on")
         mode = SYM_SKEL_ON
      case ("0", "off")
         mode = SYM_SKEL_OFF
      case ("auto")
         mode = SYM_SKEL_AUTO
      case default
         ! Unset, blank, or a word nobody documented: the request stands.
         ! A typo must not silently turn a measured default into a forced run.
      end select
   end function sym_run_skeleton_mode

   pure logical function sym_run_skeleton_size_rule(natm, norbit) result(res)
      !! Whether the skeleton Fock build is worth using for `natm` atoms in `norbit` orbits
      !! of the group. It is when the mean atom orbit size natm/norbit is at least
      !! SYM_SKEL_MIN_ORBIT, i.e. natm >= 2 * norbit. The skeleton build computes one shell
      !! quartet per orbit, so its saving is the orbit reduction. Orbit size is a cheap
      !! proxy available before the engine is built. It tracks the measured quartet
      !! reduction (cc-pVDZ, density-screened): water C2v 1.47x at 1.50, SF6 D2h 2.44x at
      !! 1.75, B2H6 D2h 3.34x at 2.67, benzene D2h 3.53x at 3.00, naphthalene 3.79x and
      !! pentacene 3.85x at 3.60. The basis does not enter.
      !!
      !! Measured ERI time (V100, cc-pVDZ, nvfortran 26.5, per steady-state Fock build, the
      !! skeleton on against --symmetry off): SF6 0.44x (full plan chosen), benzene 1.41x,
      !! naphthalene 2.07x, pentacene 2.78x (skeleton chosen). Energies match the C1 run to
      !! 2.9e-13 to 1.4e-12 Eh against a 1e-10 gate.
      !!
      !! THE THRESHOLD IS PROVISIONAL. SF6 loses at 1.75 and benzene wins at 3.00, so the
      !! break-even lies in between and the threshold sits at the low end to decline only
      !! what was measured to lose. B2H6 (2.67) is the untimed case that would settle it.
      !!
      !! Rejected predictors: the atom count (the data allow thresholds in (7, 12] only, and
      !! those also decline B2H6), the number of inequivalent atoms (SF6 and benzene both
      !! have 4), and quartets per launch against device fill (SF6 and benzene were at the
      !! same fill, yet their gains differ).
      !!
      !! Groups of order 2 and 4 (Cs, Ci, C2, C2v, C2h) are declined: an atom on a symmetry
      !! element is common there, and a ~1.5x reduction does not pay for the extra launches.
      !!
      !! TRC_SYM_SKELETON=0/1 forces either path.
      integer, intent(in) :: natm, norbit
      res = .false.
      if (natm < 1 .or. norbit < 1) return
      res = natm >= SYM_SKEL_MIN_ORBIT*norbit
   end function sym_run_skeleton_size_rule

end module trc_sym_run
