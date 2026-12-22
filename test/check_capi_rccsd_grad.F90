module check_capi_rccsd_grad_suite
   !!
   !! The analytic closed-shell RI-CCSD and RI-CCSD(T) gradients through the C ABI: trc_run_scf, trc_run_rccsd,
   !! trc_run_gradient, trc_gradient, and trc_check_rccsd_gradient before them.
   !!
   !! Reference. Water distorted to C1 (test/ccgrad_water.xyz), STO-3G (Cartesian) and cc-pVDZ (spherical), frozen
   !! core 0 and 1: pyscf's DF-RCCSD gradient (test/pyscf_refs/ccsd_grad_water_*.ref, GRAD) and, with trc_set_rccsd's
   !! triples, its DF-RCCSD(T) one (GRAD_T), every component. The SCF and the coupled cluster run at the references'
   !! tight thresholds, which also drive the Lambda equations; the Z-vector keeps the library default.
   !! check_rccsd_grad covers the solver below; here the point is what the context passes to it, so the (T) gradient
   !! is also compared with a direct trc_rccsd_gradient call.
   !!
   !! Also: trc_energy is unchanged by the gradient, and a second call gives the same gradient (the solver restarts
   !! from the amplitudes the run left); every request the gradient does not take is refused, by
   !! trc_check_rccsd_gradient before the SCF and, where an RI-CCSD runs at all, by trc_run_gradient after it, with
   !! no gradient left behind: PCM, a --df reference, an SCF loaded from a file, an unrestricted reference, and a (T)
   !! that failed after the RI-CCSD converged, each with and without (T). An open shell, a Kohn-Sham reference and an
   !! effective core potential are refused by trc_run_rccsd itself (check_capi_rccsd), so for them only the up-front
   !! check is asked; the open-shell RI-CCSD(T) is check_capi_uccsd's. Over several ranks:
   !! test/standalone/rccsd_mpi.F90.
   !!
   !! A build whose density-fitting ceilings are below the cc-pVDZ / cc-pVDZ-RIFIT shells prints SKIP.
   !!
   use, intrinsic :: iso_c_binding, only: c_int, c_double, c_ptr, c_char, c_null_char, c_null_ptr
   use pic_types, only: dp
   use pic_strings, only: to_string
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use ccsd_grad_support, only: NCASE, CASE_REF, CASE_BASIS, CASE_NFROZEN, ccsd_grad_ref_t, read_ccsd_grad_ref, &
                                geometry
   use trc_api, only: trc_basis_t, trc_pairlist_t
   use trc_basis_json, only: trc_basis_from_json
   use trc_scf_driver, only: trc_scf_result_t
   use trc_error, only: error_t
   use trc_linalg, only: trc_linalg_t
   use trc_rccsd_driver, only: trc_rccsd_options_t, trc_rccsd_state_t, trc_rccsd_solve
   use trc_rccsd_grad, only: trc_rccsd_grad_t, trc_rccsd_gradient
   use rccsd_test_support, only: run_scf
   use trc_c_interfaces, only: trc_create, trc_destroy, trc_set_molecule, trc_set_basis_json, trc_set_aux_json, &
                               trc_set_jkfit_json, trc_set_df, trc_set_convergence, trc_set_incremental, &
                               trc_set_rccsd, trc_set_rccsd_convergence, trc_set_rccsd_algorithm, &
                               trc_set_method, trc_set_pcm, &
                               trc_set_unrestricted, trc_set_symmetry, trc_save_scf, trc_load_scf, trc_run_scf, &
                               trc_run_rccsd, trc_run_gradient, trc_run_hessian, trc_gradient, trc_energy, &
                               trc_message, trc_check_rccsd_gradient, TRC_OK, TRC_ERR_NULL, TRC_ERR_UNSUPPORTED, &
                               TRC_ERR_STATE
   implicit none
   private
   public :: collect_capi_rccsd_grad

   real(dp), parameter :: TOL_GRAD = 5.0e-10_dp
   !! against pyscf, Eh/Bohr; about ten times the worst component measured (5.3e-11, STO-3G, host), which the run prints
   real(dp), parameter :: TOL_AGAIN = 1.0e-10_dp  !! a second trc_run_gradient on the same run
   real(dp), parameter :: TOL_LIBRARY = 1.0e-11_dp
   !! the C ABI against a direct trc_rccsd_gradient call, which has its own SCF (measured 2.9e-14 on the host; the
   !! run prints it)
   real(dp), parameter :: TOL_ENERGY = 1.0e-12_dp  !! trc_energy before and after the gradient
   character(len=*), parameter :: LOADED_FILE = "check_capi_rccsd_grad.scf"  !! test_loaded's SCF file, deleted after it
   real(c_double), parameter :: HI_BOND_BOHR = 1.609_c_double*1.8897261254578281_c_double

contains

   subroutine collect_capi_rccsd_grad(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [new_unittest("STO-3G, frozen core 0 and 1: the pyscf gradients", test_sto3g), &
                   new_unittest("cc-pVDZ, frozen core 0 and 1: the pyscf gradients, twice, energy kept", test_ccpvdz), &
                   new_unittest("trc_check_rccsd_gradient refuses before the SCF", test_upfront), &
                   new_unittest("(T), STO-3G, frozen core 0 and 1: the pyscf gradients", test_t_sto3g), &
                   new_unittest("(T), cc-pVDZ, frozen core 0 and 1: the pyscf gradients, twice, energy kept", &
                                test_t_ccpvdz), &
                   new_unittest("(T), cc-pVDZ: the C ABI gives the library's gradient", test_t_library), &
                   new_unittest("no (T) gradient after a (T) that failed", test_t_failed), &
                   new_unittest("an unrestricted reference is refused", test_unrestricted), &
                   new_unittest("PCM and density-fitted references are refused after the RI-CCSD", test_references), &
                   new_unittest("an SCF loaded from a file is refused", test_loaded), &
                   new_unittest("no Hessian; a dropped result leaves the SCF gradient", test_dropped)]
   end subroutine collect_capi_rccsd_grad

   function message(h) result(text)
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

   subroutine water(h, basis, nfrozen, rc, triples)
      !! A handle for the references' water, tightly converged, with no SCF run; RI-CCSD, or RI-CCSD(T) with `triples` 1
      type(c_ptr), intent(out) :: h
      character(len=*), intent(in) :: basis
      integer, intent(in) :: nfrozen
      integer(c_int), intent(out) :: rc
      integer, intent(in), optional :: triples

      integer(c_int) :: want_t
      integer :: natm
      integer, allocatable :: zint(:)
      real(dp), allocatable :: at_r(:, :)

      want_t = 0_c_int
      if (present(triples)) want_t = int(triples, c_int)
      call geometry(natm, zint, at_r)
      rc = trc_create(h)
      if (rc == TRC_OK) rc = trc_set_molecule(h, int(natm, c_int), real(zint, c_double), reshape(at_r, [3*natm]), &
                                              0_c_int, 1_c_int)
      if (rc == TRC_OK) rc = trc_set_basis_json(h, 'basis_sets/'//trim(basis)//'.json'//c_null_char)
      if (rc == TRC_OK) rc = trc_set_aux_json(h, 'basis_sets/cc-pvdz-rifit.json'//c_null_char)
      if (rc == TRC_OK) rc = trc_set_convergence(h, 1.0e-13_c_double, 1.0e-11_c_double, 100_c_int, 10_c_int)
      if (rc == TRC_OK) rc = trc_set_incremental(h, 0_c_int)
      if (rc == TRC_OK) rc = trc_set_rccsd(h, want_t, int(nfrozen, c_int), 0_c_int)
      if (rc == TRC_OK) rc = trc_set_rccsd_convergence(h, 1.0e-13_c_double, 1.0e-11_c_double, 100_c_int, 0_c_int)
   end subroutine water

   subroutine no_gradient(error, what, h)
      !! trc_gradient has nothing to give
      type(error_type), allocatable, intent(inout) :: error
      character(len=*), intent(in) :: what
      type(c_ptr), intent(in) :: h
      real(c_double) :: g(9)
      if (allocated(error)) return
      call check(error, trc_gradient(h, g) == TRC_ERR_STATE, what//": a gradient is left after the refusal")
   end subroutine no_gradient

   subroutine reference_case(error, ic, triples)
      type(error_type), allocatable, intent(inout) :: error
      integer, intent(in) :: ic, triples  !! triples 0: RI-CCSD against GRAD; 1: RI-CCSD(T) against GRAD_T

      type(ccsd_grad_ref_t) :: ref
      type(c_ptr) :: h
      real(c_double) :: g(9), again(9), e_before, e_after
      real(dp) :: worst, e_total
      integer(c_int) :: rc

      call read_ccsd_grad_ref(trim(CASE_REF(ic)), ref)
      e_total = ref%e_scf + ref%e_ccsd_corr
      if (triples == 1) e_total = ref%e_ccsd_t  ! the references' total, SCF + CCSD + (T)
      call water(h, CASE_BASIS(ic), CASE_NFROZEN(ic), rc, triples)
      call check(error, rc == TRC_OK, "setting up the handle failed")
      if (allocated(error)) return
      call check(error, trc_check_rccsd_gradient(h) == TRC_OK, "the up-front check refuses: "//message(h))
      if (allocated(error)) return
      rc = trc_run_scf(h)
      if (rc == TRC_OK) rc = trc_run_rccsd(h)
      if (rc == TRC_OK) rc = trc_energy(h, e_before)
      if (rc == TRC_OK) rc = trc_run_gradient(h)
      if (rc == TRC_OK) rc = trc_gradient(h, g)
      call check(error, rc == TRC_OK, trim(CASE_REF(ic))//": "//message(h))
      if (allocated(error)) return
      worst = maxval(abs(reshape(real(g, dp), [3, 3]) - transpose(ref%grad(:, :, 1 + triples))))
      print "(3a,i0,a,es9.2)", "  ", trim(CASE_REF(ic)), ", triples ", triples, ": worst component against pyscf ", worst
      call check(error, worst < TOL_GRAD, trim(CASE_REF(ic))//": the gradient differs from pyscf's")
      if (allocated(error)) return
      call check(error, abs(real(e_before, dp) - e_total) < 1.0e-9_dp, "trc_energy is not the total it differentiates")
      if (allocated(error)) return
      rc = trc_run_gradient(h)
      if (rc == TRC_OK) rc = trc_gradient(h, again)
      if (rc == TRC_OK) rc = trc_energy(h, e_after)
      call check(error, rc == TRC_OK, "the second gradient: "//message(h))
      if (allocated(error)) return
      print "(3a,es9.2)", "  ", trim(CASE_REF(ic)), ": second gradient against the first ", maxval(abs(again - g))
      call check(error, maxval(abs(again - g)) < TOL_AGAIN, "the second gradient differs from the first")
      if (allocated(error)) return
      call check(error, abs(e_after - e_before) < TOL_ENERGY, "the gradient changed trc_energy")
      rc = trc_destroy(h)
   end subroutine reference_case

   subroutine test_sto3g(error)
      type(error_type), allocatable, intent(out) :: error
      integer :: ic
      do ic = 1, NCASE
         if (trim(CASE_BASIS(ic)) == "sto-3g") call reference_case(error, ic, 0)
         if (allocated(error)) return
      end do
   end subroutine test_sto3g

   subroutine test_t_sto3g(error)
      type(error_type), allocatable, intent(out) :: error
      integer :: ic
      do ic = 1, NCASE
         if (trim(CASE_BASIS(ic)) == "sto-3g") call reference_case(error, ic, 1)
         if (allocated(error)) return
      end do
   end subroutine test_t_sto3g

   subroutine test_t_ccpvdz(error)
      type(error_type), allocatable, intent(out) :: error
      integer :: ic
      do ic = 1, NCASE
         if (trim(CASE_BASIS(ic)) == "cc-pvdz") call reference_case(error, ic, 1)
         if (allocated(error)) return
      end do
   end subroutine test_t_ccpvdz

   subroutine library_gradient(nfrozen, grad, message_text)
      !! trc_rccsd_gradient with `triples` on the references' water, cc-pVDZ, called as check_rccsd_grad does. `grad`
      !! is unallocated when the library gave none, and `message_text` then says why.
      integer, intent(in) :: nfrozen
      real(dp), allocatable, intent(out) :: grad(:, :)
      character(len=:), allocatable, intent(out) :: message_text

      type(trc_basis_t) :: bas, aux
      type(trc_pairlist_t) :: pl
      type(trc_scf_result_t) :: scf
      type(trc_rccsd_state_t) :: cc
      type(trc_rccsd_options_t) :: opts
      type(trc_rccsd_grad_t) :: job
      type(trc_linalg_t) :: la
      type(error_t) :: err
      integer :: natm
      integer, allocatable :: zint(:)
      real(dp), allocatable :: at_r(:, :)

      message_text = ""
      call geometry(natm, zint, at_r)
      call trc_basis_from_json("basis_sets/cc-pvdz.json", natm, zint, at_r, bas, err)
      if (.not. err%has_error()) call trc_basis_from_json("basis_sets/cc-pvdz-rifit.json", natm, zint, at_r, aux, err)
      if (err%has_error()) then
         message_text = err%get_message()
         return
      end if
      call bas%to_device()
      call aux%to_device()
      call pl%build(bas, 1.0e-12_dp)
      call pl%to_device()
      call la%init(2)
      call run_scf(bas, sum(zint)/2, scf)
      opts%nocc = sum(zint)/2
      opts%nfrozen = nfrozen
      opts%conv_energy = 1.0e-13_dp
      opts%conv_amplitude = 1.0e-11_dp
      call trc_rccsd_solve(bas, aux, pl, scf%cmo(:, :, 1), scf%eps(:, 1), opts, la, cc)
      job%opts%triples = .true.
      job%opts%lambda%conv_amplitude = 1.0e-11_dp
      job%opts%lambda%conv_norm = 1.0e-10_dp
      call trc_rccsd_gradient(bas, aux, pl, scf%cmo(:, :, 1), scf%eps(:, 1), cc, job, la)
      if (job%res%ok) then
         grad = job%grad
      else
         message_text = trim(job%res%message)
      end if
      call cc%release()
      call la%release()
      call pl%release()
      call aux%release()
      call bas%release()
   end subroutine library_gradient

   subroutine test_t_library(error)
      type(error_type), allocatable, intent(out) :: error
      type(c_ptr) :: h
      integer(c_int) :: rc
      real(c_double) :: g(9)
      real(dp), allocatable :: lib(:, :)
      character(len=:), allocatable :: why
      real(dp) :: worst

      call water(h, "cc-pvdz", 1, rc, 1)
      if (rc == TRC_OK) rc = trc_run_scf(h)
      if (rc == TRC_OK) rc = trc_run_rccsd(h)
      if (rc == TRC_OK) rc = trc_run_gradient(h)
      if (rc == TRC_OK) rc = trc_gradient(h, g)
      call check(error, rc == TRC_OK, "the C ABI's (T) gradient: "//message(h))
      if (allocated(error)) return
      rc = trc_destroy(h)
      call library_gradient(1, lib, why)
      call check(error, allocated(lib), "the library's (T) gradient: "//why)
      if (allocated(error)) return
      worst = maxval(abs(reshape(real(g, dp), [3, 3]) - lib))
      print "(a,es9.2)", "  (T), cc-pVDZ, frozen core 1: C ABI against the library ", worst
      call check(error, worst < TOL_LIBRARY, "the C ABI's (T) gradient is not the library's: "//to_string(worst, "es9.2"))
   end subroutine test_t_library

   subroutine test_ccpvdz(error)
      type(error_type), allocatable, intent(out) :: error
      integer :: ic
      do ic = 1, NCASE
         if (trim(CASE_BASIS(ic)) == "cc-pvdz") call reference_case(error, ic, 0)
         if (allocated(error)) return
      end do
   end subroutine test_ccpvdz

   subroutine test_upfront(error)
      type(error_type), allocatable, intent(out) :: error
      integer :: triples

      do triples = 0, 1
         call upfront_case(error, triples)
         if (allocated(error)) return
      end do
   end subroutine test_upfront

   subroutine upfront_case(error, triples)
      !! What trc_check_rccsd_gradient refuses, for RI-CCSD (`triples` 0) and RI-CCSD(T) (1) alike
      type(error_type), allocatable, intent(inout) :: error
      integer, intent(in) :: triples
      type(c_ptr) :: h
      integer(c_int) :: rc

      call check(error, trc_check_rccsd_gradient(c_null_ptr) == TRC_ERR_NULL, "a null handle")
      if (allocated(error)) return
      rc = trc_create(h)
      call expect(error, "no molecule", trc_check_rccsd_gradient(h), TRC_ERR_STATE, h, "molecule")
      rc = trc_destroy(h)
      call water(h, "sto-3g", 0, rc, triples)
      call check(error, trc_check_rccsd_gradient(h) == TRC_OK, "the plain setting is refused: "//message(h))
      if (allocated(error)) return
      rc = trc_set_unrestricted(h, 1_c_int)
      call expect(error, "unrestricted", trc_check_rccsd_gradient(h), TRC_ERR_UNSUPPORTED, h, "open shell")
      rc = trc_set_unrestricted(h, 0_c_int)
      rc = trc_set_method(h, "pbe"//c_null_char, 1_c_int)
      call expect(error, "Kohn-Sham", trc_check_rccsd_gradient(h), TRC_ERR_UNSUPPORTED, h, "Kohn-Sham")
      rc = trc_set_method(h, c_null_char, 1_c_int)
      rc = trc_set_pcm(h, "cpcm"//c_null_char, 78.3553_c_double, 0_c_int, 0.0_c_double)
      call expect(error, "PCM", trc_check_rccsd_gradient(h), TRC_ERR_UNSUPPORTED, h, "PCM")
      rc = trc_set_pcm(h, c_null_char, 0.0_c_double, 0_c_int, 0.0_c_double)
      rc = trc_set_jkfit_json(h, '../basis_sets/def2-universal-jkfit.json'//c_null_char)
      rc = trc_set_df(h, 1_c_int)
      call expect(error, "--df", trc_check_rccsd_gradient(h), TRC_ERR_UNSUPPORTED, h, "density-fitted")
      rc = trc_set_df(h, 0_c_int)
      rc = trc_set_rccsd(h, int(triples, c_int), 5_c_int, 0_c_int)
      call expect(error, "every occupied orbital frozen", trc_check_rccsd_gradient(h), TRC_ERR_UNSUPPORTED, h, &
                  "frozen core")
      rc = trc_set_rccsd(h, int(triples, c_int), 0_c_int, 0_c_int)
      rc = trc_set_symmetry(h, "c1"//c_null_char, 0.0_c_double)
      call check(error, trc_check_rccsd_gradient(h) == TRC_OK, "C1 with everything undone: "//message(h))
      if (allocated(error)) return
      rc = trc_set_symmetry(h, "cs"//c_null_char, 0.0_c_double)
      call expect(error, "a named group", trc_check_rccsd_gradient(h), TRC_ERR_UNSUPPORTED, h, "symmetry")
      rc = trc_destroy(h)
      if (allocated(error)) return
      ! without an auxiliary basis
      rc = trc_create(h)
      rc = trc_set_molecule(h, 2_c_int, [1.0_c_double, 1.0_c_double], &
                            [0.0_c_double, 0.0_c_double, 0.0_c_double, 0.0_c_double, 0.0_c_double, 1.4_c_double], &
                            0_c_int, 1_c_int)
      rc = trc_set_basis_json(h, 'basis_sets/sto-3g.json'//c_null_char)
      rc = trc_set_rccsd(h, int(triples, c_int), 0_c_int, 0_c_int)
      call expect(error, "no auxiliary basis", trc_check_rccsd_gradient(h), TRC_ERR_STATE, h, "auxiliary")
      rc = trc_destroy(h)
      if (allocated(error)) return
      ! an effective core potential: HI in def2-SVP carries the basis's own
      rc = trc_create(h)
      rc = trc_set_molecule(h, 2_c_int, [53.0_c_double, 1.0_c_double], &
                            [0.0_c_double, 0.0_c_double, 0.0_c_double, 0.0_c_double, 0.0_c_double, HI_BOND_BOHR], &
                            0_c_int, 1_c_int)
      rc = trc_set_basis_json(h, 'basis_sets/def2-svp.json'//c_null_char)
      rc = trc_set_aux_json(h, 'basis_sets/def2-svp-rifit.json'//c_null_char)
      rc = trc_set_rccsd(h, int(triples, c_int), 0_c_int, 0_c_int)
      call expect(error, "ECP", trc_check_rccsd_gradient(h), TRC_ERR_UNSUPPORTED, h, "ECP")
      rc = trc_destroy(h)
   end subroutine upfront_case

   subroutine test_t_failed(error)
      !! The tiled routine with a budget below one triple: the (T) refuses after the RI-CCSD converged, trc_energy is
      !! the RI-CCSD total, and the gradient of that would not be the one asked for
      type(error_type), allocatable, intent(out) :: error
      type(c_ptr) :: h
      integer(c_int) :: rc

      call water(h, "sto-3g", 0, rc, 1)
      rc = trc_set_rccsd_algorithm(h, 0_c_int, 2_c_int, 1.0e-3_c_double)
      rc = trc_run_scf(h)
      call check(error, rc == TRC_OK, "SCF: "//message(h))
      if (allocated(error)) return
      rc = trc_run_rccsd(h)
      call expect(error, "a (T) with no memory", rc, TRC_ERR_UNSUPPORTED, h, "(T) failed")
      if (allocated(error)) return
      call expect(error, "gradient after a failed (T)", trc_run_gradient(h), TRC_ERR_UNSUPPORTED, h, "(T) of the last")
      call no_gradient(error, "failed (T)", h)
      if (allocated(error)) return
      ! with the default routine the same handle differentiates (T)
      rc = trc_set_rccsd_algorithm(h, 0_c_int, 0_c_int, 0.0_c_double)
      if (rc == TRC_OK) rc = trc_run_rccsd(h)
      if (rc == TRC_OK) rc = trc_run_gradient(h)
      call check(error, rc == TRC_OK, "the (T) gradient after the failed one: "//message(h))
      rc = trc_destroy(h)
   end subroutine test_t_failed

   subroutine test_unrestricted(error)
      !! A closed shell on UHF runs the open-shell solver, which keeps nothing to differentiate
      type(error_type), allocatable, intent(out) :: error
      type(c_ptr) :: h
      integer(c_int) :: rc
      integer :: triples

      do triples = 0, 1
         call water(h, "sto-3g", 0, rc, triples)
         rc = trc_set_unrestricted(h, 1_c_int)
         rc = trc_run_scf(h)
         if (rc == TRC_OK) rc = trc_run_rccsd(h)
         call check(error, rc == TRC_OK, "RI-CCSD on UHF: "//message(h))
         if (allocated(error)) return
         call expect(error, "gradient after the open-shell solver", trc_run_gradient(h), TRC_ERR_UNSUPPORTED, h, &
                     "open-shell RI-CCSD has no analytic gradient")
         call no_gradient(error, "unrestricted", h)
         rc = trc_destroy(h)
         if (allocated(error)) return
      end do
   end subroutine test_unrestricted

   subroutine test_references(error)
      type(error_type), allocatable, intent(out) :: error
      integer :: triples

      do triples = 0, 1
         call references_case(error, triples)
         if (allocated(error)) return
      end do
   end subroutine test_references

   subroutine references_case(error, triples)
      type(error_type), allocatable, intent(inout) :: error
      integer, intent(in) :: triples
      type(c_ptr) :: h
      integer(c_int) :: rc

      call water(h, "sto-3g", 0, rc, triples)
      rc = trc_set_pcm(h, "cpcm"//c_null_char, 78.3553_c_double, 0_c_int, 0.0_c_double)
      rc = trc_run_scf(h)
      if (rc == TRC_OK) rc = trc_run_rccsd(h)
      call check(error, rc == TRC_OK, "RI-CCSD over PCM: "//message(h))
      if (allocated(error)) return
      call expect(error, "gradient over PCM", trc_run_gradient(h), TRC_ERR_UNSUPPORTED, h, "PCM")
      call no_gradient(error, "PCM", h)
      rc = trc_destroy(h)
      if (allocated(error)) return
      call water(h, "sto-3g", 0, rc, triples)
      rc = trc_set_jkfit_json(h, '../basis_sets/def2-universal-jkfit.json'//c_null_char)
      if (rc == TRC_OK) rc = trc_set_df(h, 1_c_int)
      if (rc == TRC_OK) rc = trc_set_convergence(h, 1.0e-10_c_double, 1.0e-8_c_double, 100_c_int, 10_c_int)
      if (rc == TRC_OK) rc = trc_run_scf(h)
      if (rc == TRC_OK) rc = trc_run_rccsd(h)
      call check(error, rc == TRC_OK, "RI-CCSD over a --df SCF: "//message(h))
      if (allocated(error)) return
      call expect(error, "gradient over --df", trc_run_gradient(h), TRC_ERR_UNSUPPORTED, h, "density-fitted")
      call no_gradient(error, "--df", h)
      rc = trc_destroy(h)
   end subroutine references_case

   subroutine test_loaded(error)
      !! The SCF file is deleted whether the case passes or not
      type(error_type), allocatable, intent(out) :: error
      integer :: u, ios, triples

      do triples = 0, 1
         call loaded_case(error, triples)
         open (newunit=u, file=LOADED_FILE, status="old", iostat=ios)
         if (ios == 0) close (u, status="delete")
         if (allocated(error)) return
      end do
   end subroutine test_loaded

   subroutine loaded_case(error, triples)
      type(error_type), allocatable, intent(inout) :: error
      integer, intent(in) :: triples
      type(c_ptr) :: h
      integer(c_int) :: rc
      character(len=*), parameter :: FILE = LOADED_FILE

      call water(h, "sto-3g", 0, rc, triples)
      rc = trc_run_scf(h)
      if (rc == TRC_OK) rc = trc_save_scf(h, FILE//c_null_char)
      if (rc == TRC_OK) rc = trc_load_scf(h, FILE//c_null_char)
      if (rc == TRC_OK) rc = trc_run_rccsd(h)
      call check(error, rc == TRC_OK, "RI-CCSD over a loaded SCF: "//message(h))
      if (allocated(error)) return
      call expect(error, "gradient over a loaded SCF", trc_run_gradient(h), TRC_ERR_UNSUPPORTED, h, "loaded from a file")
      call no_gradient(error, "loaded", h)
      if (allocated(error)) return
      ! an SCF run on the same handle is the context's own again
      rc = trc_run_scf(h)
      if (rc == TRC_OK) rc = trc_run_rccsd(h)
      if (rc == TRC_OK) rc = trc_run_gradient(h)
      call check(error, rc == TRC_OK, "after running the SCF: "//message(h))
      rc = trc_destroy(h)
   end subroutine loaded_case

   subroutine test_dropped(error)
      type(error_type), allocatable, intent(out) :: error
      type(c_ptr) :: h
      real(c_double) :: g_cc(9), g_scf(9), g_after(9)
      integer(c_int) :: rc

      call water(h, "sto-3g", 0, rc)
      rc = trc_run_scf(h)
      if (rc == TRC_OK) rc = trc_run_gradient(h)
      if (rc == TRC_OK) rc = trc_gradient(h, g_scf)
      if (rc == TRC_OK) rc = trc_run_rccsd(h)
      if (rc == TRC_OK) rc = trc_run_gradient(h)
      if (rc == TRC_OK) rc = trc_gradient(h, g_cc)
      call check(error, rc == TRC_OK, "SCF and RI-CCSD gradients: "//message(h))
      if (allocated(error)) return
      call check(error, maxval(abs(g_cc - g_scf)) > 1.0e-3_dp, "the RI-CCSD gradient is the SCF's")
      if (allocated(error)) return
      call expect(error, "Hessian after RI-CCSD", trc_run_hessian(h), TRC_ERR_UNSUPPORTED, h, "Hessian")
      if (allocated(error)) return
      ! a setter of the method drops its result: the gradient is the SCF's again
      rc = trc_set_rccsd(h, 0_c_int, 0_c_int, 0_c_int)
      if (rc == TRC_OK) rc = trc_run_gradient(h)
      if (rc == TRC_OK) rc = trc_gradient(h, g_after)
      call check(error, rc == TRC_OK, "after trc_set_rccsd: "//message(h))
      if (allocated(error)) return
      call check(error, maxval(abs(g_after - g_scf)) < 1.0e-9_dp, "after trc_set_rccsd the gradient is not the SCF's")
      rc = trc_destroy(h)
   end subroutine test_dropped

end module check_capi_rccsd_grad_suite

program check_capi_rccsd_grad
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite
   use ccsd_grad_support, only: supported
   use check_capi_rccsd_grad_suite, only: collect_capi_rccsd_grad
   implicit none
   integer :: stat

   stat = 0
   if (.not. supported()) then
      print "(a)", "SKIP: this build's density-fitting ceilings are below cc-pVDZ-RIFIT, no case can run"
      stop 0
   end if
   call run_testsuite(collect_capi_rccsd_grad, error_unit, stat, parallel=.false.)
   if (stat > 0) then
      write (error_unit, "(i0, a)") stat, " test(s) failed"
      error stop 1
   end if
end program check_capi_rccsd_grad
