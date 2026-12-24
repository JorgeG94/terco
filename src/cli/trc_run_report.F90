submodule (trc_run) trc_run_report
   !! Console output of the `terco` command: the banner and the energy,
   !! gradient, charge, Fukui and Hessian summaries (bodies of `trc_run`).
   use pic_strings, only: to_string
   use trc_app, only: app_element_symbol, BOHR_PER_ANGSTROM
   use trc_scf_settings, only: AUFBAU_TOL
   use trc_vib, only: trc_vib_log_table
   use trc_vib_intensities, only: trc_vib_intensity_log_table
   use trc_thermo, only: trc_thermo_log_summary
   use trc_sym_run, only: sym_run_occupied_counts
   implicit none

contains

   module function method(r) result(m)
      type(run_t), intent(in) :: r
      character(len=:), allocatable :: m
      if (len(r%func) == 0) then
         m = merge("RHF", "UHF", r%mult == 1)
      else
         m = merge("RKS", "UKS", r%mult == 1)//"/"//r%func
      end if
   end function method

   module subroutine run_banner(r)
      type(run_t), intent(in) :: r
      call global_logger%info("")
      call global_logger%info("      -----------------------------------------------------------")
      call global_logger%info("     |                  t e r c o   "//VERSION)
      call global_logger%info("     |         GPU accelerated Quantum Chemistry ")
      call global_logger%info("     |     Lead developer: Jorge Luis Galvez Vallejo, NCI")
      call global_logger%info("     |     Contributors: Fiona Yu, Albert Thie")
      call global_logger%info("     |               Powered by Fortran        ")
      call global_logger%info("      -----------------------------------------------------------")
      call global_logger%info("")
      call global_logger%info("   geometry         : "//r%geom)
      if (len_trim(r%title) > 0) call global_logger%info("   title            : "//trim(r%title))
      call global_logger%info("   atoms            : "//to_string(r%natm)//"  ("//formula(r%z, r%natm)//")")
      block
         character(len=1024) :: logline
         write (logline, "(a,i0,a,i0,a,i0)") "   charge           : ", r%chrg, "   unpaired: ", r%uhf, &
            "   electrons: ", r%nelec
         call global_logger%info(trim(logline))
      end block
      if (r%nranks > 1) then
         block
            character(len=1024) :: logline
            write (logline, "(a,i0,a)") "   ranks            : ", r%nranks, " (one GPU each)"
            call global_logger%info(trim(logline))
         end block
      end if
      call global_logger%info("   method           : "//method(r))
      if (r%tddft) then
         call global_logger%info("   excited states   : "//r%tddft_spin//" "//merge("TDA", "RPA", r%tddft_tda)//", "// &
                                 to_string(r%tddft_nroots)//" roots, root "//to_string(r%tddft_root)// &
                                 " for the total energy"//merge("; grid response off", "                   ", &
                                 len(r%func) > 0 .and. .not. r%tddft_grid_response))
      end if
      if (r%sym_lenient .and. len(r%sym_fallback) > 0) then
         ! One line, with the reason: this run takes the C1 path it always took.
         call global_logger%info("   symmetry         : on (auto), but "//r%sym_fallback// &
                                 " is not supported with symmetry yet: running in C1")
      else if (r%sym_lenient) then
         call global_logger%info("   symmetry         : on (auto, reported in the input frame)")
      else if (r%symmetry /= "off") then
         call global_logger%info("   symmetry         : "//r%symmetry)
      end if
      call global_logger%info("   basis            : "//r%basis_path)
      if (r%rimp2 .or. r%cc) call global_logger%info("   auxiliary basis  : "//r%aux_path)
      if (r%cc) then
         if (r%uhf /= 0) then
            call global_logger%info("   correlation      : "//trim(merge("RI-CCSD(T)", "RI-CCSD   ", r%cc_triples))// &
                                    " (open shell, UHF reference)")
         else
            call global_logger%info("   correlation      : "//trim(merge("RI-CCSD(T)", "RI-CCSD   ", r%cc_triples)))
         end if
      end if
      ! The AO space itself (spherical or Cartesian) is not known until the
      ! basis is loaded, below -- `summary`'s own "AO basis" line reports
      ! it, for every run, once it is.
      if (len(r%restart) > 0) then
         call global_logger%info("   SCF              : read from "//r%restart//", not run")
      else
         call global_logger%info("   guess            : "//r%guess)
      end if
      block
         character(len=1024) :: logline
         write (logline, "(a,es8.1,a,es8.1,a,es8.1)") "   convergence      : dE ", r%econv, &
            "   |FDS-SDF| ", r%gconv, "   screening ", r%thresh
         call global_logger%info(trim(logline))
      end block
      if (len(r%func) > 0) then
         block
            character(len=1024) :: logline
            write (logline, "(a,i0)") "   grid level       : ", r%grid
            if (r%vv10) write (logline, "(a,i0,a,i0)") "   grid level       : ", r%grid, &
               "   VV10: ", r%nlc_grid
            call global_logger%info(trim(logline))
         end block
      end if
      if (len(r%pcm) > 0) then
         block
            character(len=1024) :: logline
            write (logline, "(a,a,a,f0.4)") "   solvation        : ", r%pcm, ", eps ", r%eps
            call global_logger%info(trim(logline))
         end block
      end if
   end subroutine run_banner

   function formula(z, natm) result(f)
      !! Hill order: with carbon, C then H then the rest alphabetically;
      !! without, everything alphabetically.
      !!
      !! Counted once into a per-element histogram with plain loops. The
      !! previous `any(z == ia)` test came back true for every element on
      !! nvfortran/aarch64 (a GH200, 1155-atom rna9), which printed all 118
      !! symbols while `count` still gave the right numbers.
      integer, intent(in) :: natm
      integer, intent(in) :: z(:)
      integer, parameter :: NELEM = 118
      integer :: ia, k, n
      integer :: cnt(NELEM), order(NELEM)
      character(len=:), allocatable :: f
      cnt = 0
      do ia = 1, natm
         if (z(ia) >= 1 .and. z(ia) <= NELEM) cnt(z(ia)) = cnt(z(ia)) + 1
      end do
      n = 0
      if (cnt(6) > 0) then
         n = n + 1
         order(n) = 6
         if (cnt(1) > 0) then
            n = n + 1
            order(n) = 1
         end if
      end if
      k = n
      do ia = 1, NELEM
         if (cnt(ia) == 0) cycle
         if (k > 0 .and. (ia == 6 .or. (ia == 1 .and. k == 2))) cycle
         n = n + 1
         order(n) = ia
      end do
      call sort_by_symbol(order(k + 1:n))
      f = ""
      do ia = 1, n
         f = f//trim(app_element_symbol(order(ia)))
         if (cnt(order(ia)) > 1) f = f//to_string(cnt(order(ia)))
      end do
   end function formula

   subroutine sort_by_symbol(a)
      integer, intent(inout) :: a(:)
      integer :: i, j, t
      do i = 2, size(a)
         t = a(i)
         j = i - 1
         do while (j >= 1)
            if (app_element_symbol(a(j)) <= app_element_symbol(t)) exit
            a(j + 1) = a(j)
            j = j - 1
         end do
         a(j + 1) = t
      end do
   end subroutine sort_by_symbol

   module subroutine run_summary(r)
      type(run_t), intent(in) :: r
      character(len=*), parameter :: bar = "          ---------------------------------------------------"
      call global_logger%info("")
      block
         character(len=1024) :: logline
         write (logline, "(a,i0,a,a)") "   AO basis         : ", r%nao, " functions, ", &
            merge("spherical", "Cartesian", r%sph /= 0)
         call global_logger%info(trim(logline))
      end block
      if (len(r%restart) > 0) then
         call global_logger%info("   SCF              : "//to_string(r%niter) &
                                 //trim(merge(" iterations, converged    ", " iterations, NOT converged", r%conv /= 0)) &
                                 //" (read from "//r%restart//")")
      else
         call global_logger%info("   SCF              : "//to_string(r%niter) &
                                 //trim(merge(" iterations, converged    ", " iterations, NOT converged", r%conv /= 0)))
      end if
      call global_logger%info("")
      call global_logger%info(bar)
      ! "TOTAL ENERGY"/"total energy" means the SAME thing in text and
      ! JSON: the double hybrid's weighted total when one ran, the SCF
      ! total otherwise -- JSON already worked this way; this merge
      ! makes the text banner/summary agree with it, rather than
      ! renaming either key (every external reader of terco's output,
      ! metalquicha included, looks for "total energy"/"TOTAL ENERGY"
      ! by that name). "SCF ENERGY"/"scf energy" is new: always
      ! present, always the SCF-level value alone, so a caller wanting
      ! that specifically no longer has to infer it from context.
      call line("TOTAL ENERGY", merge(r%etot_dh, r%etot, r%dh .and. r%conv /= 0))
      call line("SCF ENERGY", r%etot)
      call frontier_lines(r)
      call property_lines(r)
      if (r%rimp2 .and. r%conv /= 0) then
         if (r%dh) then
            call line("PT2 CORRELATION", r%eos + r%ess)
            call line("DOUBLE HYBRID TOTAL", r%etot_dh)
         else
            call line("RI-MP2 CORRELATION", r%eos + r%ess)
            call line("TOTAL RI-MP2 ENERGY", r%etot + r%eos + r%ess)
         end if
      end if
      if (r%cc .and. r%cc_ran) call cc_lines(r)
      if (r%tddft_ran) call cc_line("ROOT "//to_string(r%tddft_root)//" TOTAL ENERGY", real(r%tddft_etot, c_double))
      call global_logger%info(bar)
      call global_logger%info("")
      call global_logger%info("   ::::::::::::::::::::::::::::::::::::::::::::::::::::::")
      call global_logger%info("   ::"//repeat(" ", 21)//"SUMMARY"//repeat(" ", 22)//"::")
      call global_logger%info("   ::::::::::::::::::::::::::::::::::::::::::::::::::::::")
      call row("total energy", merge(r%etot_dh, r%etot, r%dh .and. r%conv /= 0))
      call row("scf energy", r%etot)
      call row("nuclear repulsion", r%enuc)
      call row("one-electron energy", r%eone)
      call row("two-electron energy", r%etwo)
      if (len(r%func) > 0) call row("exchange-correlation", r%exc)
      if (len(r%pcm) > 0) call row("solvation (E_diel)", r%epcm)
      if (r%rimp2 .and. r%conv /= 0) then
         call row(merge("PT2 opposite spin   ", "RI-MP2 opposite spin", r%dh), r%eos)
         call row(merge("PT2 same spin   ", "RI-MP2 same spin", r%dh), r%ess)
         if (r%dh) call row("double hybrid total", r%etot_dh)
      end if
      if (r%cc .and. r%cc_ran) call cc_rows(r)
      if (r%tddft_ran) then
         call cc_row("tddft root "//to_string(r%tddft_root), real(r%tddft_etot, c_double))
         call cc_row("tddft excitation", real(r%tddft_omega(r%tddft_root), c_double))
      end if
      call global_logger%info("   ::::::::::::::::::::::::::::::::::::::::::::::::::::::")
   end subroutine run_summary

   subroutine cc_lines(r)
      !! The RI-CCSD(T) rows of the energy box. Totals appear only for a converged CCSD: the last iterate of a
      !! failed one is a correlation energy to look at, not an energy to use. The MP2 part is a finished energy
      !! either way. The box is 61 columns wide; a line of 12 + 24 + 18 + 7 keeps to it.
      type(run_t), intent(in) :: r

      if (.not. r%cc_converged) then
         call cc_note("RI-CCSD DID NOT CONVERGE: last iterate below")
      end if
      call cc_line("RI-MP2 CORRELATION", r%cc_e_mp2)
      call cc_line("RI-CCSD CORRELATION", r%cc_e_ccsd)
      call cc_line("TOTAL RI-MP2 ENERGY", r%etot + r%cc_e_mp2)
      if (r%cc_converged) then
         call cc_line("TOTAL RI-CCSD ENERGY", r%etot + r%cc_e_ccsd)
         if (r%cc_has_triples) then
            call cc_line("RI-CCSD (T) CORRECTION", r%cc_e_t)
            call cc_line("TOTAL RI-CCSD(T) ENERGY", r%etot + r%cc_e_ccsd + r%cc_e_t)
         end if
         if (r%nranks > 1) then
            block
               character(len=47) :: note
               if (r%cc_has_triples) then
                  note = "ladder and (T) shared by "//to_string(r%nranks)//" ranks"
               else
                  note = "ladder shared by "//to_string(r%nranks)//" ranks"
               end if
               call cc_note(note)
            end block
         end if
      end if
      if (r%cc_triples .and. .not. r%cc_has_triples) then
         if (.not. r%cc_converged) then
            call cc_note("(T) not computed: it needs a converged RI-CCSD")
         else
            call cc_note("(T) FAILED: the RI-CCSD result above stands")
         end if
      end if
   end subroutine cc_lines

   subroutine cc_note(text)
      !! A remark inside the energy box, padded to its width
      character(len=*), intent(in) :: text
      character(len=1024) :: logline
      write (logline, "(a,a47,a)") "          | ", text, " |"
      call global_logger%info(trim(logline))
   end subroutine cc_note

   subroutine cc_line(label, e)
      character(len=*), intent(in) :: label
      real(c_double), intent(in) :: e
      character(len=1024) :: logline
      write (logline, "(a,a24,f18.12,a)") "          | ", label, e, " Eh    |"
      call global_logger%info(trim(logline))
   end subroutine cc_line

   subroutine cc_rows(r)
      !! The RI-CCSD(T) rows of the SUMMARY block, in the 22-character label field of the other rows: the JSON keys
      !! for the same quantities are longer (docs/sphinx/output.md pairs them).
      type(run_t), intent(in) :: r

      call cc_count_row("ri-ccsd iterations", r%cc_niter)
      if (r%cc_converged) then
         call cc_text_row("ri-ccsd converged", "yes")
      else
         call cc_text_row("ri-ccsd converged", "NO, NOT CONVERGED")
      end if
      call cc_count_row("ri-ccsd frozen core", r%cc_nfrozen)
      if (r%cc_open) then
         ! the spaces of each spin, and the spin parts the RI-MP2 rows of the summary have (same and opposite spin)
         ! and the (T) spin cases
         call cc_count_row("ri-ccsd active occ. a", r%cc_nactive_spin(1))
         call cc_count_row("ri-ccsd active occ. b", r%cc_nactive_spin(2))
         call cc_count_row("ri-ccsd virtuals a", r%cc_nvirtual_spin(1))
         call cc_count_row("ri-ccsd virtuals b", r%cc_nvirtual_spin(2))
      else
         call cc_count_row("ri-ccsd active occ.", r%cc_nactive)
         call cc_count_row("ri-ccsd virtuals", r%cc_nvirtual)
      end if
      call cc_count_row("ri-ccsd auxiliary", r%cc_naux)
      call cc_row("ri-mp2 correlation", r%cc_e_mp2)
      if (r%cc_open) then
         call cc_row("ri-mp2 opposite spin", r%cc_e_mp2_spin(3))
         call cc_row("ri-mp2 same spin", r%cc_e_mp2_spin(1) + r%cc_e_mp2_spin(2))
      end if
      call cc_row("ri-ccsd correlation", r%cc_e_ccsd)
      if (r%cc_has_triples) call cc_row("ri-ccsd (t) correction", r%cc_e_t)
      if (r%cc_has_triples .and. r%cc_open) then
         call cc_row("ri-ccsd (t) aaa", r%cc_e_t_spin(1))
         call cc_row("ri-ccsd (t) bbb", r%cc_e_t_spin(2))
         call cc_row("ri-ccsd (t) aab", r%cc_e_t_spin(3))
         call cc_row("ri-ccsd (t) abb", r%cc_e_t_spin(4))
      end if
      if (r%cc_converged) then
         call cc_row("ri-ccsd total energy", r%etot + r%cc_e_ccsd)
         if (r%cc_has_triples) call cc_row("ri-ccsd(t) total", r%etot + r%cc_e_ccsd + r%cc_e_t)
      end if
      if (r%cc_t_failed) call cc_text_row("ri-ccsd (t) error", "FAILED")
      call cc_small_row("ri-ccsd t1 diagnostic", r%cc_t1_diagnostic)
   end subroutine cc_rows

   subroutine cc_row(label, e)
      character(len=*), intent(in) :: label
      real(c_double), intent(in) :: e
      character(len=1024) :: logline
      write (logline, "(a,a22,f22.12,a)") "   :: ", label, e, " Eh  ::"
      call global_logger%info(trim(logline))
   end subroutine cc_row

   subroutine cc_small_row(label, x)
      character(len=*), intent(in) :: label
      real(c_double), intent(in) :: x
      character(len=1024) :: logline
      write (logline, "(a,a22,f22.6,a)") "   :: ", label, x, "     ::"
      call global_logger%info(trim(logline))
   end subroutine cc_small_row

   subroutine cc_count_row(label, n)
      character(len=*), intent(in) :: label
      integer(c_int), intent(in) :: n
      character(len=1024) :: logline
      write (logline, "(a,a22,i22,a)") "   :: ", label, n, "     ::"
      call global_logger%info(trim(logline))
   end subroutine cc_count_row

   subroutine cc_text_row(label, text)
      character(len=*), intent(in) :: label, text
      character(len=1024) :: logline
      write (logline, "(a,a22,a22,a)") "   :: ", label, adjustr(text), "     ::"
      call global_logger%info(trim(logline))
   end subroutine cc_text_row
   module subroutine run_symmetry_summary(r)
      !! What the symmetry request did: the group detected and used, how far the
      !! atoms moved, the geometry (the input symmetrised in the input frame for
      !! an on/auto request, the standard frame the SCF ran on for an explicit
      !! one), the electrons per irrep, and a label on each orbital. One line
      !! says which frame the results are in. Printed only when a symmetry
      !! request ran and used a group, so a run with symmetry off, or with a
      !! on/auto request on a molecule without symmetry, is unchanged.
      type(run_t), intent(in) :: r
      character(len=1024) :: logline
      integer :: ia, ir, s, m, nmo, nocc, m0, m1, ns
      integer, allocatable :: cnt(:, :)
      character(len=64) :: tag

      call global_logger%info("")
      call global_logger%info("   symmetry         : requested "//r%symmetry//", detected "//trim(r%sym_detected)// &
                              ", used "//trim(r%sym_used))
      if (.not. r%sym_active) then
         call global_logger%info("                      no symmetry in the SCF (the group used is C1)")
         return
      end if
      write (logline, "(a,es9.2,a)") "   symmetrisation   : largest atom displacement ", r%sym_residual, " Bohr"
      call global_logger%info(trim(logline))
      if (r%sym_input_frame) then
         call global_logger%info("   frame            : results are in your INPUT frame (rotated back from the "// &
                                 trim(r%sym_used)//" standard frame the SCF ran in)")
         call global_logger%info("   geometry, input frame, symmetrised (Angstrom)")
      else
         call global_logger%info("   NOTE: the coordinates below, the gradient and the orbitals are in the STANDARD FRAME of "// &
                                 trim(r%sym_used)//":")
         call global_logger%info("         the molecule is symmetrised, moved to its centre of nuclear charge and rotated "// &
                                 "to the group's axes")
         call global_logger%info("         (--json symmetry.frame rotation and symmetry.frame origin map the input to it).")
         call global_logger%info("   geometry, standard frame (Angstrom)")
      end if
      do ia = 1, r%natm
         write (logline, "(a,i4,2x,a2,3f16.8)") "   ", ia, app_element_symbol(r%z(ia)), r%geom_std(:, ia)/BOHR_PER_ANGSTROM
         call global_logger%info(trim(logline))
      end do
      if (.not. allocated(r%sym_mo_irrep)) return
      ns = r%nspin
      nmo = size(r%sym_occ, 1)
      allocate (cnt(r%sym_nirrep, ns))
      do s = 1, ns
         cnt(:, s) = sym_run_occupied_counts(r%sym_mo_irrep(1:nmo, s), r%sym_occ(:, s) > 0.0_dp, r%sym_nirrep)
      end do
      if (ns == 1) then
         call global_logger%info("   irrep  SO functions  occupied orbitals")
      else
         call global_logger%info("   irrep  SO functions  occupied orbitals (alpha / beta)")
      end if
      do ir = 1, r%sym_nirrep
         if (ns == 1) then
            write (logline, "(a,a6,i12,i12)") "   ", trim(r%sym_irrep_names(ir)), r%sym_irrep_dim(ir), cnt(ir, 1)
         else
            write (logline, "(a,a6,i12,i8,a,i0)") "   ", trim(r%sym_irrep_names(ir)), r%sym_irrep_dim(ir), cnt(ir, 1), &
               " / ", cnt(ir, 2)
         end if
         call global_logger%info(trim(logline))
      end do
      do s = 1, ns
         nocc = count(r%sym_occ(:, s) > 0.0_dp)
         ! Every orbital of a small molecule; a window around the frontier otherwise.
         m0 = 1
         m1 = nmo
         if (nmo > 50) then
            m0 = max(1, nocc - 14)
            m1 = min(nmo, nocc + 10)
         end if
         call global_logger%info("")
         tag = "   orbitals"
         if (ns == 2) tag = merge("   orbitals (alpha)", "   orbitals (beta) ", s == 1)
         if (m0 > 1 .or. m1 < nmo) tag = trim(tag)//", window around the HOMO"
         call global_logger%info(trim(tag)//": index  irrep  energy (Eh)  occupation")
         do m = m0, m1
            write (logline, "(a,i8,2x,a6,f18.10,f8.1)") "   ", m, trim(r%sym_irrep_names(max(1, r%sym_mo_irrep(m, s)))), &
               r%sym_eps(m, s), r%sym_occ(m, s)
            call global_logger%info(trim(logline))
         end do
      end do
   end subroutine run_symmetry_summary

   module subroutine run_gradient_summary(r)
      !! Per-atom analytic nuclear gradient (Eh/Bohr), plus the RMS and the
      !! largest per-atom norm -- the two scalars an optimiser's own
      !! convergence check usually gates on. `r%gradient` is already
      !! filled by the time this is called (trc_main's own job, right
      !! after `trc_gradient`).
      type(run_t), intent(in) :: r
      real(dp) :: rms, gmax
      integer :: ia
      call global_logger%info("")
      call global_logger%info("   gradient (Eh/Bohr)")
      call global_logger%info("   ----------------------------------------------------------")
      do ia = 1, r%natm
         block
            character(len=1024) :: logline
            write (logline, "(a,i4,2x,a2,3f16.8)") "   ", ia, app_element_symbol(r%z(ia)), r%gradient(:, ia)
            call global_logger%info(trim(logline))
         end block
      end do
      rms = sqrt(sum(r%gradient**2)/real(3*r%natm, dp))
      gmax = sqrt(maxval(sum(r%gradient**2, dim=1)))
      call global_logger%info("   ----------------------------------------------------------")
      block
         character(len=1024) :: logline
         write (logline, "(a,es12.4)") "   RMS gradient     : ", rms
         call global_logger%info(trim(logline))
      end block
      block
         character(len=1024) :: logline
         write (logline, "(a,es12.4)") "   max |gradient|   : ", gmax
         call global_logger%info(trim(logline))
      end block
   end subroutine run_gradient_summary

   module subroutine run_charges_summary(r)
      !! Per-atom charges (e) of each scheme --charges named, and their
      !! sum, which matches the molecular charge to round-off: Hirshfeld's
      !! are renormalised to Tr(D S) (trc_hirshfeld.F90), CHELPG's are fitted
      !! under that constraint (trc_chelpg.F90). Both arrays are filled by
      !! the time this is called (trc_main's own job, right after the
      !! trc_*_charges calls).
      type(run_t), intent(in) :: r
      if (allocated(r%hirshfeld_charges)) call charges_table(r, "hirshfeld", r%hirshfeld_charges)
      if (allocated(r%chelpg_charges)) call charges_table(r, "chelpg", r%chelpg_charges)
   end subroutine run_charges_summary

   subroutine charges_table(r, scheme, charges)
      type(run_t), intent(in) :: r
      character(len=*), intent(in) :: scheme
      real(dp), intent(in) :: charges(:)
      character(len=1024) :: logline
      integer :: ia
      call global_logger%info("")
      call global_logger%info("   "//scheme//" charges (e)")
      call global_logger%info("   ----------------------------------------------------------")
      do ia = 1, r%natm
         write (logline, "(a,i4,2x,a2,f16.8)") "   ", ia, app_element_symbol(r%z(ia)), charges(ia)
         call global_logger%info(trim(logline))
      end do
      call global_logger%info("   ----------------------------------------------------------")
      write (logline, "(a,es12.4)") "   sum              : ", sum(charges)
      call global_logger%info(trim(logline))
   end subroutine charges_table

   module subroutine run_fukui_summary(r)
      !! Per-atom Fukui indices (f+, f-, f0), condensed with `r%fukui`'s charges, and their
      !! sums, each of which should be one electron to round-off --
      !! `r%fukui_f_plus`/`fukui_f_minus`/`fukui_f_zero` are already
      !! filled by the time this is called (trc_main's own job, right
      !! after `trc_fukui_scheme`).
      type(run_t), intent(in) :: r
      integer :: ia
      call global_logger%info("")
      if (r%fukui == "chelpg") then
         call global_logger%info("   CHELPG-condensed Fukui indices")
      else
         call global_logger%info("   Hirshfeld-condensed Fukui indices")
      end if
      call global_logger%info("   ----------------------------------------------------------")
      call global_logger%info("     atom            f+          f-          f0")
      do ia = 1, r%natm
         block
            character(len=1024) :: logline
            write (logline, "(a,i4,2x,a2,3f12.6)") "   ", ia, app_element_symbol(r%z(ia)), &
               r%fukui_f_plus(ia), r%fukui_f_minus(ia), r%fukui_f_zero(ia)
            call global_logger%info(trim(logline))
         end block
      end do
      call global_logger%info("   ----------------------------------------------------------")
      block
         character(len=1024) :: logline
         write (logline, "(a,3f12.6)") "   sum             ", sum(r%fukui_f_plus), &
            sum(r%fukui_f_minus), sum(r%fukui_f_zero)
         call global_logger%info(trim(logline))
      end block
      call global_logger%info("")
      call global_logger%info("   f+ is where the molecule accepts charge, f- where it gives "// &
                              "it up; f0 is their average.")
   end subroutine run_fukui_summary

   module subroutine run_hessian_summary(r)
      !!
      !! The frequency table and thermochemistry summary for --hessian,
      !! through trc_vib's/trc_thermo's own logger helpers -- `r%freq_cm1`
      !! etc. and `r%thermo` are already filled by trc_main itself, right
      !! after trc_vibrational_analysis/trc_thermochemistry succeed.
      !!
      type(run_t), intent(in) :: r
      call global_logger%info("")
      call global_logger%info("   vibrational analysis and thermochemistry (--hessian)")
      call global_logger%info("   ----------------------------------------------------------")
      block
         character(len=1024) :: logline
         character(len=32) :: how
         how = "analytic"
         if (r%hess_method == "fd") write (how, "(a,f0.4,a)") "step ", r%hess_step, " Bohr"
         write (logline, "(a,a,a,a,a,i0,a,i0)") "   ", trim(how), "   masses: ", r%masses_kind, &
            "   symmetry number: ", r%sym_number, " (not determined automatically)   mult: ", r%mult
         call global_logger%info(trim(logline))
      end block
      call trc_vib_log_table(r%freq_cm1, r%redmass_amu, r%force_const)
      if (allocated(r%ir_km_mol)) call trc_vib_intensity_log_table(r%freq_cm1, r%ir_km_mol, r%raman_a4_amu, r%raman_depol)
      call trc_thermo_log_summary(r%thermo)
   end subroutine run_hessian_summary

   subroutine property_lines(r)
      !! The dipole moment (a.u., origin at zero) and, for an unrestricted run, <S^2> and 2S + 1 of the final SCF.
      type(run_t), intent(in) :: r
      if (r%has_dipole) then
         call line("DIPOLE X", real(r%dipole(1), c_double), "au")
         call line("DIPOLE Y", real(r%dipole(2), c_double), "au")
         call line("DIPOLE Z", real(r%dipole(3), c_double), "au")
         call line("DIPOLE TOTAL", real(norm2(r%dipole), c_double), "au")
      end if
      if (r%has_spin_square) then
         call line("<S^2>", real(r%spin_square, c_double), "  ")
         call line("MULTIPLICITY 2S+1", real(r%spin_multiplicity, c_double), "  ")
      end if
   end subroutine property_lines

   subroutine frontier_lines(r)
      !! HOMO/LUMO rows of the energy box: one pair for a restricted run,
      !! an alpha and a beta pair for an unrestricted one.
      type(run_t), intent(in) :: r
      character(len=8), parameter :: tag(2) = ["(alpha) ", "(beta)  "]
      integer :: s
      do s = 1, r%nspin
         if (r%nspin == 1) then
            if (r%has_homo(s)) call line("HOMO", real(r%homo(s), c_double))
            if (r%has_lumo(s)) call line("LUMO", real(r%lumo(s), c_double))
         else
            if (r%has_homo(s)) call line("HOMO "//trim(tag(s)), real(r%homo(s), c_double))
            if (r%has_lumo(s)) call line("LUMO "//trim(tag(s)), real(r%lumo(s), c_double))
         end if
      end do
      ! A maximum-overlap run can hold an excited determinant, and a direct
      ! minimisation can end on one, whose HOMO lies above its LUMO: say so
      ! instead of leaving a negative gap to read.
      if (any(r%has_homo(1:r%nspin) .and. r%has_lumo(1:r%nspin) .and. r%lumo(1:r%nspin) + AUFBAU_TOL < r%homo(1:r%nspin))) then
         call global_logger%info("          | the occupation is not aufbau: a virtual level lies below the HOMO")
      end if
   end subroutine frontier_lines

   subroutine line(label, e, unit)
      character(len=*), intent(in) :: label
      real(c_double), intent(in) :: e
      character(len=*), intent(in), optional :: unit
         !! "Eh" when absent
      character(len=2) :: u
      u = "Eh"
      if (present(unit)) u = unit
      block
         character(len=1024) :: logline
         write (logline, "(a,a20,f22.12,a,a,a)") "          | ", label, e, " ", u, "    |"
         call global_logger%info(trim(logline))
      end block
   end subroutine line

   subroutine row(label, e)
      character(len=*), intent(in) :: label
      real(c_double), intent(in) :: e
      block
         character(len=1024) :: logline
         write (logline, "(a,a22,f22.12,a)") "   :: ", label, e, " Eh  ::"
         call global_logger%info(trim(logline))
      end block
   end subroutine row

end submodule trc_run_report
