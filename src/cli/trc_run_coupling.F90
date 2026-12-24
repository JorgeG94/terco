submodule (trc_run) trc_run_coupling
   !! The CLI side of the indirect spin-spin couplings (`--spin-spin-coupling`): what is refused before any work, the
   !! calls into the library and the report (bodies of `trc_run`). The JSON block is trc_run_json's.
   use trc_app, only: app_element_symbol
   use trc_capi, only: trc_check_spin_coupling, trc_run_spin_coupling, trc_spin_coupling_matrices, &
                       trc_spin_coupling_isotopes
   use trc_run_codes, only: RUN_CODE_UNSUPPORTED
   implicit none

contains

   module subroutine run_coupling_parse(r)
      !! What the options alone rule out. The functional, the solvent, the spin state and the core potential are the
      !! library's to judge (`run_coupling_check`).
      type(run_t), intent(inout) :: r
      character(len=:), allocatable :: why

      if (.not. r%coupling) return
      why = ""
      if (r%nranks > 1) then
         why = "the response path is not rank-split; run it on a single rank"
      else if (r%rimp2) then
         why = "RI-MP2/double-hybrid couplings are not implemented"
      else if (r%cc) then
         why = "RI-CCSD couplings are not implemented"
      end if
      if (len(why) > 0) call die_coupling(r, why)
   end subroutine run_coupling_parse

   subroutine die_coupling(r, why)
      !! End the run with the reason `run_coupling_parse` refuses it for. In a routine of its own because nvfortran 26.9
      !! passed a wrong length for a message joined in that routine's call to `run_die`, and printed "terco: -"
      !! (trc_run_cc's `die_options_alone` has the same defect).
      type(run_t), intent(in) :: r
      character(len=*), intent(in) :: why
      call run_die(r, "--spin-spin-coupling: "//why, RUN_CODE_UNSUPPORTED)
   end subroutine die_coupling

   module subroutine run_coupling_check(r)
      !! The library's own refusals, before the SCF.
      type(run_t), intent(inout) :: r

      if (r%coupling) call run_api(r, trc_check_spin_coupling(r%h))
   end subroutine run_coupling_check

   module subroutine run_coupling_execute(r)
      !! The couplings on the SCF the handle holds, read back and printed: one line per pair.
      type(run_t), intent(inout) :: r
      real(c_double), allocatable :: j(:), k(:), g(:)
      integer(c_int), allocatable :: mass(:)
      character(len=128) :: line
      integer :: ia, ib

      r%stage = "spin_spin_coupling"
      allocate (j(r%natm**2), k(r%natm**2), g(r%natm), mass(r%natm))
      call run_api(r, trc_run_spin_coupling(r%h))
      call run_api(r, trc_spin_coupling_matrices(r%h, j, k))
      call run_api(r, trc_spin_coupling_isotopes(r%h, mass, g))
      r%j_hz = reshape(real(j, dp), [r%natm, r%natm])
      r%k_reduced = reshape(real(k, dp), [r%natm, r%natm])
      r%isotope = int(mass)
      r%g_factor = real(g, dp)
      r%coupling_ran = .true.
      if (.not. r%rank0) return
      call global_logger%info("")
      call global_logger%info("   spin-spin couplings, Fermi-contact term only (no spin-dipole or spin-orbit terms)")
      call global_logger%info("   ------------------------------------------------------------")
      call global_logger%info("      atom A       atom B          J (Hz)    K (10^19 T^2/J)")
      do ia = 1, r%natm
         do ib = ia + 1, r%natm
            write (line, "(a,i5,1x,a,i5,1x,a,f14.4,f17.5)") "   ", ia, atom_label(r, ia), ib, atom_label(r, ib), &
               r%j_hz(ia, ib), r%k_reduced(ia, ib)
            if (min(r%isotope(ia), r%isotope(ib)) == 0) line = trim(line)//"  (no isotope: K only)"
            call global_logger%info(trim(line))
         end do
      end do
      call global_logger%info("   ------------------------------------------------------------")
   end subroutine run_coupling_execute

   function atom_label(r, ia) result(label)
      !! The isotope label of an atom, or its bare element.
      type(run_t), intent(in) :: r
      integer, intent(in) :: ia
      character(len=6) :: label
      label = run_isotope_label(r, ia)
      if (len_trim(label) == 0) label = app_element_symbol(r%z(ia))
   end function atom_label

end submodule trc_run_coupling
