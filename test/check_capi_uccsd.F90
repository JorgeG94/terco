module check_capi_uccsd_suite
   !!
   !! Open-shell RI-CCSD and RI-CCSD(T) through the C ABI: trc_run_rccsd on an unrestricted (UHF) reference, and what
   !! trc_rccsd_energy, trc_rccsd_spin_energies, trc_rccsd_dimensions, trc_rccsd_spin_dimensions and trc_energy report
   !! after it; the refusals an unrestricted reference adds; and that a closed shell still takes the restricted solver.
   !!
   !! Reference. NH2 and triplet O2, cc-pVDZ with cc-pVDZ-RIFIT, frozen core by element (-1: 1 for NH2, 2 for O2, the
   !! anchors' counts), the geometries of test/nh2.xyz and test/o2.xyz converted with CODATA 2018: pyscf's DF-UCCSD(T) in
   !! test/pyscf_refs/uccsd_ints_{nh2,o2}.ref (E_SCF, E_MP2_AA/BB/AB, E_CCSD_CORR, E_T, E_CCSD_T). The handle converges
   !! the UHF to 1e-12 (energy and commutator, full Fock builds, as uccsd_test_support's run_uhf) and the iteration to
   !! 1e-12 / 1e-10, as check_uccsd_run does, with the tolerances of the restricted C ABI check (check_capi_rccsd):
   !!   E_MP2 and each part   1e-10      E_CCSD correlation   1e-10      E(T)   3e-12      CCSD(T) total   3e-11
   !!
   !! Cases, each able to fail:
   !!   - NH2: the energies above, the spin parts adding up to E_MP2 and E(T), trc_energy the CCSD(T) total, the frozen
   !!     core -1 reported as 1, and the spaces of each spin (the anchors' NOA, NOB, NVA, NVB, NAUX);
   !!   - triplet O2: the energies above;
   !!   - the (T) host reference (triples_routine 1) and the default routine agree on E(T) and every spin case (1e-12);
   !!   - max_iterations 2: TRC_ERR_NOCONV, converged = 0, the MP2 parts present, no (T) and trc_energy the SCF energy;
   !!   - the (T) refusing after a converged RI-CCSD (a budget of 1e-6 MiB, below one triple of the GEMM routine, the
   !!     default in every build): TRC_ERR_UNSUPPORTED with "(T) failed", has_triples = 0, the CCSD kept and
   !!     trc_energy its total;
   !!   - the refusals of an unrestricted reference, each by its status and message: the closed-shell ladder forms,
   !!     the closed-shell (T) routines (2 to 5), the streamed and shared (vv|P) on, every occupied orbital frozen, a Kohn-Sham (UKS) reference; on triplet O2 a
   !!     frozen core that empties the beta spin while two alpha electrons stay correlated, and one larger than the
   !!     beta spin's occupied count (both TRC_ERR_BADARG, as every occupied orbital frozen is);
   !!   - fewer than two correlated electrons succeed with exactly zero: NH2 with 4 frozen orbitals per spin (one
   !!     alpha electron left) gives TRC_OK, E_MP2 = E_CCSD = E(T) = 0 and every spin part 0, converged in 0
   !!     iterations, has_triples 1, trc_energy the SCF energy; triplet H2 (no beta electron, two alpha) is still
   !!     refused (TRC_ERR_UNSUPPORTED) with the integrals' message. More than one rank is refused too, but
   !!     needs an MPI build and a communicator, which a single-process check does not have: it is not exercised here.
   !!   - closed-shell continuity: RHF water still runs the restricted solver (open_shell 0) with pyscf's DF-CCSD(T)
   !!     numbers (test/pyscf_refs/rccsd_ints_w1.ref), and the same water forced unrestricted runs the open-shell solver
   !!     (open_shell 1, aaa = bbb, aab = abb) and gives the restricted energies.
   !!
   !! A build whose density-fitting ceilings are below the cc-pVDZ / cc-pVDZ-RIFIT shells prints SKIP and exits.
   !!
   use, intrinsic :: iso_c_binding, only: c_int, c_double, c_ptr, c_char, c_null_char
   use pic_types, only: dp
   use pic_strings, only: to_string
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use trc_test_basis, only: read_xyz
   use trc_df_kernels, only: DF_LMAX, DF_LMAX_AUX
   use uccsd_ref_energies, only: uccsd_refs_t, read_uccsd_refs, read_radical_xyz
   use rccsd_ref_energies, only: rccsd_refs_t, read_rccsd_refs
   use trc_uccsd_triples, only: trc_uccsd_triples_options_t
   use trc_capi, only: trc_set_rccsd_vv_stream, trc_set_rccsd_vv_shared
   use trc_c_interfaces, only: trc_create, trc_destroy, trc_set_molecule, trc_set_basis_json, trc_set_aux_json, &
                               trc_set_convergence, trc_set_incremental, trc_set_rccsd, trc_set_rccsd_convergence, &
                               trc_set_rccsd_algorithm, trc_set_method, trc_set_unrestricted, trc_run_scf, &
                               trc_run_rccsd, trc_run_gradient, trc_rccsd_energy, trc_rccsd_spin_energies, trc_rccsd_dimensions, &
                               trc_gradient, trc_check_rccsd_gradient, TRC_ERR_STATE, &
                               trc_rccsd_spin_dimensions, trc_energy, trc_message, TRC_OK, TRC_ERR_BADARG, &
                               TRC_ERR_UNSUPPORTED, TRC_ERR_NOCONV
   implicit none
   private
   public :: collect_capi_uccsd, supported

   real(dp), parameter :: TOL_MP2 = 1.0e-10_dp     !! E_MP2 and its parts against pyscf (check_capi_rccsd's TOL_MP2)
   real(dp), parameter :: TOL_CORR = 1.0e-10_dp    !! E_CCSD correlation against pyscf
   real(dp), parameter :: TOL_T = 3.0e-12_dp       !! E(T) against pyscf
   real(dp), parameter :: TOL_TOTAL = 3.0e-11_dp   !! the CCSD(T) total energy against pyscf
   real(dp), parameter :: TOL_ROUTINES = 1.0e-12_dp
   !! the (T) host reference and the device routine on the same amplitudes, per spin case
   real(dp), parameter :: TOL_SUM = 1.0e-13_dp
   !! parts against their sum: the same numbers added in another order
   real(dp), parameter :: TOL_CLOSED = 1.0e-10_dp
   !! closed-shell water: the unrestricted solver against the restricted one, both converged to 1e-12 / 1e-10

   character(len=*), parameter :: NH2_REF = "uccsd_ints_nh2.ref"
   character(len=*), parameter :: O2_REF = "uccsd_ints_o2.ref"

contains

   subroutine collect_capi_uccsd(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("nh2 RI-CCSD(T) matches pyscf: MP2 parts, CCSD, (T), totals, spaces", test_nh2), &
                  new_unittest("triplet o2 RI-CCSD(T) matches pyscf", test_o2), &
                  new_unittest("the (T) host reference and the default routine agree per spin case", test_routines), &
                  new_unittest("max_iterations 2: NOCONV, the last energies, no (T)", test_noconv), &
                  new_unittest("(T) refused after a converged RI-CCSD: the CCSD result stands", test_triples_refused), &
                  new_unittest("the refusals of an unrestricted reference, each by its message", test_refusals), &
                  new_unittest("one correlated electron gives exactly zero; triplet H2 is refused", test_uncorrelated), &
                  new_unittest("closed shell: RHF runs restricted, forced UHF gives the same energies", test_closed) &
                  ]
   end subroutine collect_capi_uccsd

   function supported() result(ok)
      !! cc-pVDZ is d and cc-pVDZ-RIFIT has f on N and O: both within the build's density-fitting ceilings
      logical :: ok
      ok = DF_LMAX >= 2 .and. DF_LMAX_AUX >= 3
   end function supported

   function message(h) result(text)
      !! The handle's last message
      type(c_ptr), intent(in) :: h
      character(len=:), allocatable :: text
      character(kind=c_char) :: buffer(512)
      integer(c_int) :: rc
      integer :: i
      rc = trc_message(h, buffer, 512_c_int)
      text = ""
      do i = 1, size(buffer)
         if (buffer(i) == c_null_char) exit
         text = text//buffer(i)
      end do
   end function message

   subroutine radical_handle(error, h, xyz, multiplicity, triples, nfrozen)
      !! A handle for the radical `xyz`, cc-pVDZ / cc-pVDZ-RIFIT, RI-CCSD set with the references' convergence, UHF run
      type(error_type), allocatable, intent(out) :: error
      type(c_ptr), intent(out) :: h
      character(len=*), intent(in) :: xyz
      integer, intent(in) :: multiplicity, triples, nfrozen
      integer(c_int) :: rc
      integer :: natm
      real(dp), allocatable :: charges(:), coords(:)

      call read_radical_xyz(xyz, natm, charges, coords)
      rc = trc_create(h)
      if (rc == TRC_OK) rc = trc_set_molecule(h, int(natm, c_int), real(charges, c_double), real(coords, c_double), &
                                              0_c_int, int(multiplicity, c_int))
      if (rc == TRC_OK) rc = trc_set_basis_json(h, 'basis_sets/cc-pvdz.json'//c_null_char)
      if (rc == TRC_OK) rc = trc_set_aux_json(h, 'basis_sets/cc-pvdz-rifit.json'//c_null_char)
      ! uccsd_test_support's run_uhf: 1e-12 on the energy and the commutator, full Fock builds
      if (rc == TRC_OK) rc = trc_set_convergence(h, 1.0e-12_c_double, 1.0e-12_c_double, 400_c_int, 10_c_int)
      if (rc == TRC_OK) rc = trc_set_incremental(h, 0_c_int)
      if (rc == TRC_OK) rc = trc_set_rccsd(h, int(triples, c_int), int(nfrozen, c_int), 0_c_int)
      if (rc == TRC_OK) rc = trc_set_rccsd_convergence(h, 1.0e-12_c_double, 1.0e-10_c_double, 200_c_int, 0_c_int)
      call check(error, rc == TRC_OK, xyz//": setting up the handle failed")
      if (allocated(error)) return
      rc = trc_run_scf(h)
      call check(error, rc == TRC_OK, xyz//": the UHF failed: "//message(h))
   end subroutine radical_handle

   subroutine expect(error, what, rc, want, h, word)
      !! `rc` is `want` and the handle's message contains `word`
      type(error_type), allocatable, intent(inout) :: error
      character(len=*), intent(in) :: what, word
      integer(c_int), intent(in) :: rc, want
      type(c_ptr), intent(in) :: h
      if (allocated(error)) return
      call check(error, rc == want, what//": status "//to_string(int(rc))//", wanted "//to_string(int(want))// &
                 " ("//message(h)//")")
      if (allocated(error)) return
      call check(error, index(message(h), word) > 0, what//": the message '"//message(h)//"' does not contain '"//word//"'")
   end subroutine expect

   subroutine compare(error, label, x, ref, tol)
      !! |x - ref| < tol, with both numbers in the message
      type(error_type), allocatable, intent(inout) :: error
      character(len=*), intent(in) :: label
      real(dp), intent(in) :: x, ref, tol
      if (allocated(error)) return
      call check(error, abs(x - ref) < tol, label//" "//to_string(x, "f22.14")//" vs "//to_string(ref, "f22.14")// &
                 ", |difference| "//to_string(abs(x - ref), "es9.2")//" (tolerance "//to_string(tol, "es8.1")//")")
   end subroutine compare

   subroutine energies_vs_pyscf(error, h, refname, label)
      !! A converged (T) run on handle `h` against the anchor `refname`: E_MP2 and its parts, E_CCSD, E(T), the spin
      !! cases adding up to E(T), and trc_energy the CCSD(T) total
      type(error_type), allocatable, intent(inout) :: error
      type(c_ptr), intent(in) :: h
      character(len=*), intent(in) :: refname, label
      type(uccsd_refs_t) :: refs
      real(c_double) :: e_mp2, e_ccsd, e_t, t1, e_total, maa, mbb, mab, taaa, tbbb, taab, tabb
      integer(c_int) :: rc, iterations, converged, has_triples, open_shell

      call read_uccsd_refs(refname, refs)
      rc = trc_rccsd_energy(h, e_mp2, e_ccsd, e_t, t1, iterations, converged, has_triples)
      call check(error, rc == TRC_OK .and. converged == 1 .and. has_triples == 1, label//": not a converged (T) result")
      if (allocated(error)) return
      rc = trc_rccsd_spin_energies(h, open_shell, maa, mbb, mab, taaa, tbbb, taab, tabb)
      call check(error, rc == TRC_OK .and. open_shell == 1, label//": trc_rccsd_spin_energies says the run was not "// &
                 "open-shell ("//to_string(int(rc))//", "//to_string(int(open_shell))//")")
      if (allocated(error)) return
      call compare(error, label//": E_MP2 aa", maa, refs%e_mp2_aa, TOL_MP2)
      call compare(error, label//": E_MP2 bb", mbb, refs%e_mp2_bb, TOL_MP2)
      call compare(error, label//": E_MP2 ab", mab, refs%e_mp2_ab, TOL_MP2)
      call compare(error, label//": E_MP2", e_mp2, refs%e_mp2_aa + refs%e_mp2_bb + refs%e_mp2_ab, TOL_MP2)
      call compare(error, label//": E_MP2 against its parts", e_mp2, maa + mbb + mab, TOL_SUM)
      call compare(error, label//": E_CCSD", e_ccsd, refs%e_ccsd_corr, TOL_CORR)
      call compare(error, label//": E(T)", e_t, refs%e_t, TOL_T)
      call compare(error, label//": E(T) against its spin cases", e_t, taaa + tbbb + taab + tabb, TOL_SUM)
      if (allocated(error)) return
      call check(error, taaa < 0.0_c_double .and. tbbb < 0.0_c_double .and. taab < 0.0_c_double .and. &
                 tabb < 0.0_c_double, label//": a (T) spin case is not negative: "//to_string(taaa, "es10.3")//" "// &
                 to_string(tbbb, "es10.3")//" "//to_string(taab, "es10.3")//" "//to_string(tabb, "es10.3"))
      if (allocated(error)) return
      rc = trc_energy(h, e_total)
      call check(error, rc == TRC_OK, label//": trc_energy failed")
      call compare(error, label//": trc_energy (the CCSD(T) total)", e_total, refs%e_ccsd_t, TOL_TOTAL)
      if (allocated(error)) return
      print "(a)", "  measured, "//label//": |E_MP2| "//to_string(abs(e_mp2 - refs%e_mp2_aa - refs%e_mp2_bb - &
                                                                        refs%e_mp2_ab), "es9.2")//", |E_CCSD| "// &
         to_string(abs(e_ccsd - refs%e_ccsd_corr), "es9.2")//", |E(T)| "//to_string(abs(e_t - refs%e_t), "es9.2")// &
         ", |total| "//to_string(abs(e_total - refs%e_ccsd_t), "es9.2")//", "//to_string(int(iterations))//" iterations"
   end subroutine energies_vs_pyscf

   subroutine test_nh2(error)
      type(error_type), allocatable, intent(out) :: error
      type(c_ptr) :: h
      type(uccsd_refs_t) :: refs
      integer(c_int) :: rc, nf, na, nv, nx, noa, nob, nva, nvb
      real(c_double) :: g(9)

      if (.not. supported()) return
      call radical_handle(error, h, "nh2.xyz", 2, 1, -1)
      if (allocated(error)) return
      rc = trc_run_rccsd(h)
      call check(error, rc == TRC_OK, "nh2: trc_run_rccsd returned "//to_string(int(rc))//": "//message(h))
      if (allocated(error)) return
      call energies_vs_pyscf(error, h, NH2_REF, "nh2")
      if (allocated(error)) return
      call read_uccsd_refs(NH2_REF, refs)
      rc = trc_rccsd_dimensions(h, nf, na, nv, nx)
      call check(error, rc == TRC_OK .and. nf == refs%nfrozen .and. na == refs%noa .and. nv == refs%nva .and. &
                 nx == refs%naux, "nh2: trc_rccsd_dimensions "//to_string(int(nf))//" "//to_string(int(na))//" "// &
                 to_string(int(nv))//" "//to_string(int(nx))//", not the anchor's nfrozen "//to_string(refs%nfrozen)// &
                 ", alpha o "//to_string(refs%noa)//" v "//to_string(refs%nva)//", naux "//to_string(refs%naux))
      if (allocated(error)) return
      rc = trc_rccsd_spin_dimensions(h, noa, nob, nva, nvb)
      call check(error, rc == TRC_OK .and. noa == refs%noa .and. nob == refs%nob .and. nva == refs%nva .and. &
                 nvb == refs%nvb, "nh2: trc_rccsd_spin_dimensions "//to_string(int(noa))//" "//to_string(int(nob))// &
                 " "//to_string(int(nva))//" "//to_string(int(nvb))//", not the anchor's "//to_string(refs%noa)//" "// &
                 to_string(refs%nob)//" "//to_string(refs%nva)//" "//to_string(refs%nvb))
      if (allocated(error)) return
      ! The open-shell result has no gradient: trc_run_gradient must refuse it, not differentiate stale closed-shell
      ! state, and trc_check_rccsd_gradient says so up front.
      rc = trc_run_gradient(h)
      call check(error, rc == TRC_ERR_UNSUPPORTED .and. index(message(h), "open-shell RI-CCSD has no analytic gradient") > 0, &
                 "nh2: trc_run_gradient after an open-shell RI-CCSD(T) returned "//to_string(int(rc))//": "//message(h))
      if (allocated(error)) return
      rc = trc_gradient(h, g)
      call check(error, rc == TRC_ERR_STATE, "nh2: a gradient is left after the refusal")
      if (allocated(error)) return
      rc = trc_check_rccsd_gradient(h)
      call check(error, rc == TRC_ERR_UNSUPPORTED .and. index(message(h), "open") > 0, &
                 "nh2: trc_check_rccsd_gradient returned "//to_string(int(rc))//": "//message(h))
      rc = trc_destroy(h)
   end subroutine test_nh2

   subroutine test_o2(error)
      type(error_type), allocatable, intent(out) :: error
      type(c_ptr) :: h
      integer(c_int) :: rc

      if (.not. supported()) return
      call radical_handle(error, h, "o2.xyz", 3, 1, -1)
      if (allocated(error)) return
      rc = trc_run_rccsd(h)
      call check(error, rc == TRC_OK, "o2: trc_run_rccsd returned "//to_string(int(rc))//": "//message(h))
      if (allocated(error)) return
      call energies_vs_pyscf(error, h, O2_REF, "o2 triplet")
      if (allocated(error)) return
      ! the frozen core against a triplet's spins (9 alpha, 7 beta electrons): 7 frozen leave the beta spin empty and
      ! two alpha ones, 8 are more than the beta spin has; both TRC_ERR_BADARG, as every occupied orbital frozen is
      rc = trc_set_rccsd(h, 0_c_int, 7_c_int, 0_c_int)
      call expect(error, "o2, nfrozen 7", trc_run_rccsd(h), TRC_ERR_BADARG, h, &
                  "leaves the beta spin without an active occupied orbital while the other keeps 2")
      rc = trc_set_rccsd(h, 0_c_int, 8_c_int, 0_c_int)
      call expect(error, "o2, nfrozen 8", trc_run_rccsd(h), TRC_ERR_BADARG, h, &
                  "the frozen core of 8 orbitals per spin is more than the 7 occupied orbitals of the beta spin")
      rc = trc_destroy(h)
   end subroutine test_o2

   subroutine test_routines(error)
      type(error_type), allocatable, intent(out) :: error
      type(c_ptr) :: h
      real(c_double) :: e_mp2, e_ccsd, t1, maa, mbb, mab
      real(c_double) :: e_t(2), cases(4, 2)
      integer(c_int) :: rc, iterations, converged, has_triples, open_shell
      integer :: k

      if (.not. supported()) return
      call radical_handle(error, h, "nh2.xyz", 2, 1, -1)
      if (allocated(error)) return
      do k = 1, 2
         ! 1: the build's default routine (0), 2: the host reference (1)
         rc = trc_set_rccsd_algorithm(h, 0_c_int, int(k - 1, c_int), 0.0_c_double)
         if (rc == TRC_OK) rc = trc_run_rccsd(h)
         call check(error, rc == TRC_OK, "triples_routine "//to_string(k - 1)//": "//message(h))
         if (allocated(error)) return
         rc = trc_rccsd_energy(h, e_mp2, e_ccsd, e_t(k), t1, iterations, converged, has_triples)
         rc = trc_rccsd_spin_energies(h, open_shell, maa, mbb, mab, cases(1, k), cases(2, k), cases(3, k), cases(4, k))
         call check(error, has_triples == 1, "triples_routine "//to_string(k - 1)//": no (T)")
         if (allocated(error)) return
      end do
      call check(error, maxval(abs(cases(:, 1) - cases(:, 2))) < TOL_ROUTINES .and. abs(e_t(1) - e_t(2)) < TOL_ROUTINES, &
                 "the default (T) routine and the host reference differ: E(T) "//to_string(e_t(1), "es22.14")//" vs "// &
                 to_string(e_t(2), "es22.14")//", worst spin case "// &
                 to_string(maxval(abs(cases(:, 1) - cases(:, 2))), "es9.2"))
      print "(a)", "  measured: default vs reference (T), worst spin case "// &
         to_string(maxval(abs(cases(:, 1) - cases(:, 2))), "es9.2")
      rc = trc_destroy(h)
   end subroutine test_routines

   subroutine test_noconv(error)
      type(error_type), allocatable, intent(out) :: error
      type(c_ptr) :: h
      type(uccsd_refs_t) :: refs
      real(c_double) :: e_mp2, e_ccsd, e_t, t1, e_total, maa, mbb, mab, taaa, tbbb, taab, tabb
      integer(c_int) :: rc, iterations, converged, has_triples, open_shell

      if (.not. supported()) return
      call radical_handle(error, h, "nh2.xyz", 2, 1, -1)
      if (allocated(error)) return
      call read_uccsd_refs(NH2_REF, refs)
      rc = trc_set_rccsd_convergence(h, 1.0e-12_c_double, 1.0e-10_c_double, 2_c_int, 0_c_int)
      call expect(error, "max_iterations 2", trc_run_rccsd(h), TRC_ERR_NOCONV, h, "")
      if (allocated(error)) return
      call check(error, len_trim(message(h)) > 0, "max_iterations 2: NOCONV without a message")
      if (allocated(error)) return
      rc = trc_rccsd_energy(h, e_mp2, e_ccsd, e_t, t1, iterations, converged, has_triples)
      call check(error, rc == TRC_OK .and. converged == 0 .and. has_triples == 0 .and. iterations == 2 .and. &
                 e_t == 0.0_c_double .and. e_ccsd < 0.0_c_double, "max_iterations 2: trc_rccsd_energy converged "// &
                 to_string(int(converged))//", has_triples "//to_string(int(has_triples))//", iterations "// &
                 to_string(int(iterations))//", E_CCSD "//to_string(e_ccsd, "es12.4"))
      if (allocated(error)) return
      call check(error, abs(e_ccsd - refs%e_ccsd_corr) > 1.0e-6_dp, "max_iterations 2: E_CCSD is already the converged one")
      if (allocated(error)) return
      rc = trc_rccsd_spin_energies(h, open_shell, maa, mbb, mab, taaa, tbbb, taab, tabb)
      call check(error, rc == TRC_OK .and. open_shell == 1 .and. abs(mab - refs%e_mp2_ab) < TOL_MP2 .and. &
                 taaa == 0.0_c_double .and. tbbb == 0.0_c_double .and. taab == 0.0_c_double .and. tabb == 0.0_c_double, &
                 "max_iterations 2: the spin parts are not the MP2 ones with no (T)")
      if (allocated(error)) return
      rc = trc_energy(h, e_total)
      call compare(error, "max_iterations 2: trc_energy (the UHF energy)", e_total, refs%e_scf, 1.0e-9_dp)
      rc = trc_destroy(h)
   end subroutine test_noconv

   subroutine test_triples_refused(error)
      type(error_type), allocatable, intent(out) :: error
      type(c_ptr) :: h
      type(uccsd_refs_t) :: refs
      real(c_double) :: e_mp2, e_ccsd, e_t, t1, e_total
      integer(c_int) :: rc, iterations, converged, has_triples
      type(trc_uccsd_triples_options_t) :: default_triples
      !! its `use_device` is what triples_routine 0 runs: the GEMM routine, in every build

      if (.not. supported()) return
      call radical_handle(error, h, "nh2.xyz", 2, 1, -1)
      if (allocated(error)) return
      call read_uccsd_refs(NH2_REF, refs)
      ! 1e-6 MiB is 1 byte: below one triple of the GEMM routine, which triples_routine 0 runs in every build (a host
      ! build too: the reference, with no budget, is never the default)
      call check(error, default_triples%use_device, "triples_routine 0 is not the GEMM routine in this build")
      if (allocated(error)) return
      rc = trc_set_rccsd_algorithm(h, 0_c_int, 0_c_int, 1.0e-6_c_double)
      call check(error, rc == TRC_OK, "a budget of 1e-6 MiB was refused by the setter")
      if (allocated(error)) return
      call expect(error, "a (T) budget of one byte", trc_run_rccsd(h), TRC_ERR_UNSUPPORTED, h, "(T) failed")
      if (allocated(error)) return
      rc = trc_rccsd_energy(h, e_mp2, e_ccsd, e_t, t1, iterations, converged, has_triples)
      call check(error, rc == TRC_OK .and. converged == 1 .and. has_triples == 0 .and. e_t == 0.0_c_double, &
                 "after the (T) refusal: converged "//to_string(int(converged))//", has_triples "// &
                 to_string(int(has_triples)))
      if (allocated(error)) return
      call compare(error, "after the (T) refusal: E_CCSD", e_ccsd, refs%e_ccsd_corr, TOL_CORR)
      rc = trc_energy(h, e_total)
      call compare(error, "after the (T) refusal: trc_energy (the CCSD total)", e_total, refs%e_scf + refs%e_ccsd_corr, &
                   TOL_TOTAL)
      rc = trc_destroy(h)
   end subroutine test_triples_refused

   subroutine test_refusals(error)
      type(error_type), allocatable, intent(out) :: error
      type(c_ptr) :: h
      integer(c_int) :: rc

      if (.not. supported()) return
      call radical_handle(error, h, "nh2.xyz", 2, 1, -1)
      if (allocated(error)) return
      rc = trc_set_rccsd_algorithm(h, 1_c_int, 0_c_int, 0.0_c_double)
      call expect(error, "ladder 1 (assembled)", trc_run_rccsd(h), TRC_ERR_UNSUPPORTED, h, "set ladder 0 (auto)")
      rc = trc_set_rccsd_algorithm(h, 2_c_int, 0_c_int, 0.0_c_double)
      call expect(error, "ladder 2 (direct)", trc_run_rccsd(h), TRC_ERR_UNSUPPORTED, h, "set ladder 0 (auto)")
      rc = trc_set_rccsd_algorithm(h, 0_c_int, 2_c_int, 0.0_c_double)
      call expect(error, "triples_routine 2 (tiled)", trc_run_rccsd(h), TRC_ERR_UNSUPPORTED, h, &
                  "2 (tiled), 3 (ijk), 4 (vtile) and 5 (vblock) of trc_set_rccsd_algorithm are closed-shell ones")
      rc = trc_set_rccsd_algorithm(h, 0_c_int, 3_c_int, 0.0_c_double)
      call expect(error, "triples_routine 3 (ijk)", trc_run_rccsd(h), TRC_ERR_UNSUPPORTED, h, &
                  "2 (tiled), 3 (ijk), 4 (vtile) and 5 (vblock) of trc_set_rccsd_algorithm are closed-shell ones")
      rc = trc_set_rccsd_algorithm(h, 0_c_int, 4_c_int, 0.0_c_double)
      call expect(error, "triples_routine 4 (vtile)", trc_run_rccsd(h), TRC_ERR_UNSUPPORTED, h, &
                  "4 (vtile) and 5 (vblock) of trc_set_rccsd_algorithm are closed-shell ones")
      rc = trc_set_rccsd_algorithm(h, 0_c_int, 5_c_int, 0.0_c_double)
      call expect(error, "triples_routine 5 (vblock)", trc_run_rccsd(h), TRC_ERR_UNSUPPORTED, h, &
                  "4 (vtile) and 5 (vblock) of trc_set_rccsd_algorithm are closed-shell ones")
      rc = trc_set_rccsd_algorithm(h, 0_c_int, 0_c_int, 0.0_c_double)
      ! the streamed and the node-shared (vv|P) are the closed-shell solver's: on is refused, auto and off are not
      rc = trc_set_rccsd_vv_stream(h, 1_c_int)
      call expect(error, "vv_stream on", trc_run_rccsd(h), TRC_ERR_UNSUPPORTED, h, "are closed-shell options")
      rc = trc_set_rccsd_vv_stream(h, 0_c_int)
      rc = trc_set_rccsd_vv_shared(h, 1_c_int)
      call expect(error, "vv_shared on", trc_run_rccsd(h), TRC_ERR_UNSUPPORTED, h, "are closed-shell options")
      rc = trc_set_rccsd_vv_shared(h, 0_c_int)
      if (allocated(error)) return
      ! the routine does not matter without (T): the CCSD runs (at two iterations, which is all this needs)
      rc = trc_set_rccsd(h, 0_c_int, -1_c_int, 0_c_int)
      rc = trc_set_rccsd_convergence(h, 1.0e-12_c_double, 1.0e-10_c_double, 2_c_int, 0_c_int)
      call expect(error, "triples_routine 3 without (T)", trc_run_rccsd(h), TRC_ERR_NOCONV, h, "")
      rc = trc_set_rccsd_algorithm(h, 0_c_int, 0_c_int, 0.0_c_double)
      ! NH2 has 5 alpha and 4 beta electrons: 5 frozen leave nothing (4 leave one correlated electron: test_uncorrelated)
      rc = trc_set_rccsd(h, 0_c_int, 5_c_int, 0_c_int)
      call expect(error, "nfrozen 5", trc_run_rccsd(h), TRC_ERR_BADARG, h, "every occupied orbital is frozen")
      rc = trc_destroy(h)
      if (allocated(error)) return
      ! a UKS reference
      call radical_handle(error, h, "nh2.xyz", 2, 1, -1)
      if (allocated(error)) return
      rc = trc_set_method(h, "pbe"//c_null_char, 1_c_int)
      rc = trc_set_convergence(h, 1.0e-8_c_double, 1.0e-6_c_double, 200_c_int, 10_c_int)
      rc = trc_run_scf(h)
      call check(error, rc == TRC_OK, "the UKS NH2 SCF failed: "//message(h))
      if (allocated(error)) return
      call expect(error, "a UKS reference", trc_run_rccsd(h), TRC_ERR_UNSUPPORTED, h, "needs a Hartree-Fock reference")
      rc = trc_destroy(h)
   end subroutine test_refusals

   subroutine test_uncorrelated(error)
      type(error_type), allocatable, intent(out) :: error
      type(c_ptr) :: h
      real(c_double) :: e_mp2, e_ccsd, e_t, t1, e_total, e_scf, maa, mbb, mab, taaa, tbbb, taab, tabb
      integer(c_int) :: rc, iterations, converged, has_triples, open_shell
      integer :: natm
      real(dp), allocatable :: charges(:), coords(:)

      if (.not. supported()) return
      call radical_handle(error, h, "nh2.xyz", 2, 1, 4)
      if (allocated(error)) return
      rc = trc_energy(h, e_scf)
      call expect(error, "nh2, nfrozen 4 (one correlated alpha electron)", trc_run_rccsd(h), TRC_OK, h, &
                  "fewer than two correlated electrons")
      if (allocated(error)) return
      rc = trc_rccsd_energy(h, e_mp2, e_ccsd, e_t, t1, iterations, converged, has_triples)
      call check(error, rc == TRC_OK .and. converged == 1 .and. has_triples == 1 .and. iterations == 0, &
                 "one correlated electron: converged "//to_string(int(converged))//", has_triples "// &
                 to_string(int(has_triples))//", iterations "//to_string(int(iterations)))
      if (allocated(error)) return
      call check(error, e_mp2 == 0.0_c_double .and. e_ccsd == 0.0_c_double .and. e_t == 0.0_c_double .and. &
                 t1 == 0.0_c_double, "one correlated electron: E_MP2 "//to_string(e_mp2, "es10.2")//", E_CCSD "// &
                 to_string(e_ccsd, "es10.2")//", E(T) "//to_string(e_t, "es10.2")//", not exactly 0")
      if (allocated(error)) return
      rc = trc_rccsd_spin_energies(h, open_shell, maa, mbb, mab, taaa, tbbb, taab, tabb)
      call check(error, rc == TRC_OK .and. open_shell == 1 .and. all([maa, mbb, mab, taaa, tbbb, taab, tabb] == &
                 0.0_c_double), "one correlated electron: a spin part is not exactly 0")
      if (allocated(error)) return
      rc = trc_energy(h, e_total)
      call check(error, rc == TRC_OK .and. e_total == e_scf, "one correlated electron: trc_energy "// &
                 to_string(e_total, "f20.12")//" is not the SCF energy "//to_string(e_scf, "f20.12"))
      rc = trc_destroy(h)
      if (allocated(error)) return
      ! triplet H2: two alpha electrons and no beta one, still refused with the integrals' message
      natm = 2
      charges = [1.0_dp, 1.0_dp]
      coords = [0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.4_dp]
      rc = trc_create(h)
      if (rc == TRC_OK) rc = trc_set_molecule(h, int(natm, c_int), real(charges, c_double), real(coords, c_double), &
                                              0_c_int, 3_c_int)
      if (rc == TRC_OK) rc = trc_set_basis_json(h, 'basis_sets/cc-pvdz.json'//c_null_char)
      if (rc == TRC_OK) rc = trc_set_aux_json(h, 'basis_sets/cc-pvdz-rifit.json'//c_null_char)
      if (rc == TRC_OK) rc = trc_set_rccsd(h, 0_c_int, -1_c_int, 0_c_int)
      if (rc == TRC_OK) rc = trc_run_scf(h)
      call check(error, rc == TRC_OK, "triplet H2: the UHF failed: "//message(h))
      if (allocated(error)) return
      call expect(error, "triplet H2", trc_run_rccsd(h), TRC_ERR_UNSUPPORTED, h, &
                  "the beta spin has no active occupied orbital; a spin without one is not supported yet")
      rc = trc_destroy(h)
   end subroutine test_uncorrelated

   subroutine water_handle(error, h, unrestricted)
      !! check_capi_rccsd's water (hirshfeld_water.xyz through trc_test_basis's reader, the geometry of its anchor),
      !! cc-pVDZ / cc-pVDZ-RIFIT, frozen 1, with (T), the SCF converged as there; `unrestricted` forces UHF
      type(error_type), allocatable, intent(out) :: error
      type(c_ptr), intent(out) :: h
      logical, intent(in) :: unrestricted
      integer(c_int) :: rc
      integer :: natm
      integer, allocatable :: zint(:)
      real(dp), allocatable :: at_r(:, :)

      call read_xyz("hirshfeld_water.xyz", natm, zint, at_r)
      rc = trc_create(h)
      if (rc == TRC_OK) rc = trc_set_molecule(h, int(natm, c_int), real(zint, c_double), reshape(at_r, [3*natm]), &
                                              0_c_int, 1_c_int)
      if (rc == TRC_OK) rc = trc_set_basis_json(h, 'basis_sets/cc-pvdz.json'//c_null_char)
      if (rc == TRC_OK) rc = trc_set_aux_json(h, 'basis_sets/cc-pvdz-rifit.json'//c_null_char)
      if (rc == TRC_OK) rc = trc_set_convergence(h, 1.0e-13_c_double, 1.0e-11_c_double, 100_c_int, 10_c_int)
      if (rc == TRC_OK) rc = trc_set_incremental(h, 0_c_int)
      if (rc == TRC_OK .and. unrestricted) rc = trc_set_unrestricted(h, 1_c_int)
      if (rc == TRC_OK) rc = trc_set_rccsd(h, 1_c_int, 1_c_int, 0_c_int)
      if (rc == TRC_OK) rc = trc_set_rccsd_convergence(h, 1.0e-12_c_double, 1.0e-10_c_double, 100_c_int, 0_c_int)
      call check(error, rc == TRC_OK, "setting up the water handle failed")
      if (allocated(error)) return
      rc = trc_run_scf(h)
      call check(error, rc == TRC_OK, "the water SCF failed: "//message(h))
      if (allocated(error)) return
      rc = trc_run_rccsd(h)
      call check(error, rc == TRC_OK, "water: trc_run_rccsd returned "//to_string(int(rc))//": "//message(h))
   end subroutine water_handle

   subroutine test_closed(error)
      type(error_type), allocatable, intent(out) :: error
      type(c_ptr) :: h
      type(rccsd_refs_t) :: refs
      real(c_double) :: e_mp2(2), e_ccsd(2), e_t(2), t1(2), e_total(2), maa, mbb, mab, taaa, tbbb, taab, tabb
      integer(c_int) :: rc, iterations, converged, has_triples, open_shell
      integer :: k

      if (.not. supported()) return
      call read_rccsd_refs("rccsd_ints_w1.ref", refs)
      do k = 1, 2
         ! 1: RHF, the restricted solver; 2: forced UHF, the open-shell solver
         call water_handle(error, h, k == 2)
         if (allocated(error)) return
         rc = trc_rccsd_energy(h, e_mp2(k), e_ccsd(k), e_t(k), t1(k), iterations, converged, has_triples)
         call check(error, rc == TRC_OK .and. converged == 1 .and. has_triples == 1, "water "//to_string(k)// &
                    ": not a converged (T) result")
         if (allocated(error)) return
         rc = trc_rccsd_spin_energies(h, open_shell, maa, mbb, mab, taaa, tbbb, taab, tabb)
         call check(error, rc == TRC_OK .and. open_shell == k - 1, "water, "//trim(merge("RHF       ", "forced UHF", &
                    k == 1))//": open_shell is "//to_string(int(open_shell)))
         if (allocated(error)) return
         if (k == 2) then
            call compare(error, "forced UHF water: (T) aaa against bbb", taaa, tbbb, TOL_CLOSED)
            call compare(error, "forced UHF water: (T) aab against abb", taab, tabb, TOL_CLOSED)
            call compare(error, "forced UHF water: MP2 aa against bb", maa, mbb, TOL_CLOSED)
         end if
         rc = trc_energy(h, e_total(k))
         rc = trc_destroy(h)
         if (allocated(error)) return
      end do
      ! the restricted run is still the restricted one: pyscf's DF-CCSD(T) numbers at check_capi_rccsd's tolerances
      call compare(error, "RHF water: E_CCSD vs pyscf", e_ccsd(1), refs%e_ccsd_corr, TOL_CORR)
      call compare(error, "RHF water: E(T) vs pyscf", e_t(1), refs%e_t, TOL_T)
      call compare(error, "RHF water: total vs pyscf", e_total(1), refs%e_ccsd_t, TOL_TOTAL)
      ! and the open-shell solver on the same closed shell gives the same energies
      call compare(error, "forced UHF water: E_MP2 vs RHF", e_mp2(2), e_mp2(1), TOL_CLOSED)
      call compare(error, "forced UHF water: E_CCSD vs RHF", e_ccsd(2), e_ccsd(1), TOL_CLOSED)
      call compare(error, "forced UHF water: E(T) vs RHF", e_t(2), e_t(1), TOL_CLOSED)
      call compare(error, "forced UHF water: T1 diagnostic vs RHF", t1(2), t1(1), 1.0e-8_dp)
      call compare(error, "forced UHF water: total vs RHF", e_total(2), e_total(1), TOL_CLOSED)
      print "(a)", "  measured, forced UHF water minus RHF: E_CCSD "//to_string(abs(e_ccsd(2) - e_ccsd(1)), "es9.2")// &
         ", E(T) "//to_string(abs(e_t(2) - e_t(1)), "es9.2")//", total "//to_string(abs(e_total(2) - e_total(1)), "es9.2")// &
         "; RHF vs pyscf: E_CCSD "//to_string(abs(e_ccsd(1) - refs%e_ccsd_corr), "es9.2")//", E(T) "// &
         to_string(abs(e_t(1) - refs%e_t), "es9.2")
   end subroutine test_closed

end module check_capi_uccsd_suite

program check_capi_uccsd
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite
   use check_capi_uccsd_suite, only: collect_capi_uccsd, supported
   implicit none
   integer :: stat
   if (.not. supported()) then
      print "(a)", "SKIP check_capi_uccsd: this build's density-fitting ceilings are below cc-pVDZ-RIFIT"
      stop 0
   end if
   stat = 0
   call run_testsuite(collect_capi_uccsd, error_unit, stat, parallel=.false.)
   if (stat > 0) then
      write (error_unit, "(i0, a)") stat, " test(s) failed"
      error stop 1
   end if
end program check_capi_uccsd
