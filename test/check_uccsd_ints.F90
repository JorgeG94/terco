module check_uccsd_ints_suite
   !!
   !! The fitted integral blocks of open-shell RI-CCSD(T) (src/post_hf/ccsd/trc_uccsd_ints.F90), the
   !! MP2 amplitudes and the energy functional (trc_uccsd_inter.F90) against pyscf's DF-UCCSD on a
   !! UHF reference: NH2 (frozen 1) and a Cs HO2 (frozen 2) with every block probed, triplet O2
   !! (frozen 2) by its energies only; cc-pVDZ with cc-pVDZ-RIFIT, spherical.
   !!
   !! pyscf never runs here: test/pyscf_refs/generate.py (case gen_uccsd_ints) wrote
   !! uccsd_ints_<molecule>.ref. The probes are rccsd_ints's (a norm and three contractions with the MO
   !! dipole integrals), taken over the active orbitals of both spins stacked so that a mixed block
   !! such as (ia|JB) meets the alpha-beta dipole matrices; see uccsd_test_support.
   !!
   !! Beside the anchors: UMP2 against terco's own unrestricted RI-MP2 on the same orbitals; water
   !! through the unrestricted type with the RHF orbitals for both spins against the restricted type
   !! (alpha = beta = restricted blocks, mixed = same-spin, UMP2 = RMP2, the energy functional at
   !! nonzero t1); NH2 with and without a frozen core (the frozen-core blocks are sub-blocks); NH2 built with
   !! the default options (only the blocks the solver and the (T) read, the same numbers, the rest never
   !! allocated); every refusal, each by its message; and fewer than two correlated electrons (NH2's orbitals with one
   !! active electron of either spin), built with no array at all and a UMP2 energy of exactly zero.
   !!
   use pic_types, only: dp
   use pic_strings, only: to_string
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use trc_api, only: trc_basis_t, trc_pairlist_t, trc_bind_device
   use trc_scf_driver, only: trc_scf_result_t
   use trc_rimp2_driver, only: trc_urimp2_run, trc_rimp2_result_t, trc_rimp2_options_t, rimp2_driver_mo_to_cart
   use trc_rccsd_ints, only: trc_rccsd_ints_t, trc_rccsd_ints_options_t
   use trc_rccsd_inter, only: trc_rccsd_amps_t, trc_rccsd_scratch_t, rccsd_inter_mp2_guess, rccsd_inter_energy
   use trc_uccsd_ints, only: trc_uccsd_ints_t, trc_uccsd_ints_options_t, UCCSD_ALPHA, UCCSD_BETA
   use trc_uccsd_inter, only: trc_uccsd_amps_t, uccsd_inter_energy, uccsd_inter_mp2_guess
   use trc_linalg, only: trc_linalg_t
   use rccsd_test_support, only: TOL_PROBE, PROBE_FLOOR, load_molecule, run_scf, mo_dipoles
   use uccsd_test_support, only: NUMOL, UMOL_LABEL, UMOL_REF, UMOL_NFROZEN, UMOL_PROBES, load_open_shell, run_uhf, &
                                 uprobe2, uprobe4, fixed_t1
   use pyscf_ref_io, only: ref_require, ref_close, ref_read_int, ref_read_real, ref_read_vector
   implicit none
   private
   public :: collect_check_uccsd_ints

   integer, parameter :: NCASE = 5
   integer, parameter :: NBLOCK = 14
   character(len=7), parameter :: BLOCK_NAME(NBLOCK) = [character(len=7) :: "oooo_aa", "ooov_aa", "oovv_aa", &
                                                        "ovov_aa", "oooo_bb", "ooov_bb", "oovv_bb", "ovov_bb", &
                                                        "oooo_ab", "ooov_ab", "ooov_ba", "oovv_ab", "oovv_ba", "ovov_ab"]
   character(len=4), parameter :: BLOCK_SPACES(NBLOCK) = [character(len=4) :: "oooo", "ooov", "oovv", "ovov", &
                                                          "OOOO", "OOOV", "OOVV", "OVOV", &
                                                          "ooOO", "ooOV", "OOov", "ooVV", "OOvv", "ovOV"]

   real(dp), parameter :: TOL_SCF = 1.0e-10_dp     !! E_SCF against pyscf: the same UHF state
   real(dp), parameter :: TOL_MP2 = 1.0e-10_dp     !! each UMP2 part, and E(t1, t2), against pyscf
   real(dp), parameter :: TOL_RIMP2 = 1.0e-11_dp   !! UMP2 against trc_urimp2_run, same orbitals
   real(dp), parameter :: TOL_ALGEBRA = 1.0e-12_dp !! identities of terco's own numbers (same orbitals both sides)

   logical :: computed = .false.
   logical :: ok_case(NCASE, NUMOL)
   character(len=600) :: msg_case(NCASE, NUMOL)
   logical :: ok_closed = .false., ok_frozen = .false., ok_refusals = .false., ok_lean = .false.
   character(len=600) :: msg_closed = "not run", msg_frozen = "not run", msg_refusals = "not run", msg_lean = "not run"

contains

   subroutine collect_check_uccsd_ints(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("nh2: E_SCF vs pyscf", nh2_scf), &
                  new_unittest("nh2: UMP2 parts vs pyscf and RI-MP2", nh2_mp2), &
                  new_unittest("nh2: block probes vs pyscf", nh2_probes), &
                  new_unittest("nh2: MP2 amplitudes and E(t1, t2) vs pyscf", nh2_energy), &
                  new_unittest("nh2: B consistency and aux blocking", nh2_algebra), &
                  new_unittest("ho2: E_SCF vs pyscf", ho2_scf), &
                  new_unittest("ho2: UMP2 parts vs pyscf and RI-MP2", ho2_mp2), &
                  new_unittest("ho2: block probes vs pyscf", ho2_probes), &
                  new_unittest("ho2: MP2 amplitudes and E(t1, t2) vs pyscf", ho2_energy), &
                  new_unittest("ho2: B consistency and aux blocking", ho2_algebra), &
                  new_unittest("o2 triplet: E_SCF vs pyscf", o2_scf), &
                  new_unittest("o2 triplet: UMP2 parts vs pyscf and RI-MP2", o2_mp2), &
                  new_unittest("o2 triplet: E(t1, t2) vs pyscf", o2_energy), &
                  new_unittest("water closed shell: unrestricted = restricted", closed_shell), &
                  new_unittest("nh2 frozen core: sub-blocks of the all-electron blocks", frozen_core), &
                  new_unittest("nh2 default build: the solver's blocks only, the same numbers", lean_build), &
                  new_unittest("refusals: each by its message, nothing left allocated", refusals) &
                  ]
   end subroutine collect_check_uccsd_ints

   subroutine nh2_scf(error)
      !! One wrapper per case: a unittest must not depend on which ran before it.
      type(error_type), allocatable, intent(out) :: error
      call run_case(error, 1, 1)
   end subroutine nh2_scf

   subroutine nh2_mp2(error)
      type(error_type), allocatable, intent(out) :: error
      call run_case(error, 2, 1)
   end subroutine nh2_mp2

   subroutine nh2_probes(error)
      type(error_type), allocatable, intent(out) :: error
      call run_case(error, 3, 1)
   end subroutine nh2_probes

   subroutine nh2_energy(error)
      type(error_type), allocatable, intent(out) :: error
      call run_case(error, 4, 1)
   end subroutine nh2_energy

   subroutine nh2_algebra(error)
      type(error_type), allocatable, intent(out) :: error
      call run_case(error, 5, 1)
   end subroutine nh2_algebra

   subroutine ho2_scf(error)
      type(error_type), allocatable, intent(out) :: error
      call run_case(error, 1, 2)
   end subroutine ho2_scf

   subroutine ho2_mp2(error)
      type(error_type), allocatable, intent(out) :: error
      call run_case(error, 2, 2)
   end subroutine ho2_mp2

   subroutine ho2_probes(error)
      type(error_type), allocatable, intent(out) :: error
      call run_case(error, 3, 2)
   end subroutine ho2_probes

   subroutine ho2_energy(error)
      type(error_type), allocatable, intent(out) :: error
      call run_case(error, 4, 2)
   end subroutine ho2_energy

   subroutine ho2_algebra(error)
      type(error_type), allocatable, intent(out) :: error
      call run_case(error, 5, 2)
   end subroutine ho2_algebra

   subroutine o2_scf(error)
      type(error_type), allocatable, intent(out) :: error
      call run_case(error, 1, 3)
   end subroutine o2_scf

   subroutine o2_mp2(error)
      type(error_type), allocatable, intent(out) :: error
      call run_case(error, 2, 3)
   end subroutine o2_mp2

   subroutine o2_energy(error)
      type(error_type), allocatable, intent(out) :: error
      call run_case(error, 4, 3)
   end subroutine o2_energy

   subroutine closed_shell(error)
      type(error_type), allocatable, intent(out) :: error
      call ensure_computed()
      call check(error, ok_closed, trim(msg_closed))
   end subroutine closed_shell

   subroutine frozen_core(error)
      type(error_type), allocatable, intent(out) :: error
      call ensure_computed()
      call check(error, ok_frozen, trim(msg_frozen))
   end subroutine frozen_core

   subroutine lean_build(error)
      type(error_type), allocatable, intent(out) :: error
      call ensure_computed()
      call check(error, ok_lean, trim(msg_lean))
   end subroutine lean_build

   subroutine refusals(error)
      type(error_type), allocatable, intent(out) :: error
      call ensure_computed()
      call check(error, ok_refusals, trim(msg_refusals))
   end subroutine refusals

   subroutine run_case(error, ic, im)
      type(error_type), allocatable, intent(out) :: error
      integer, intent(in) :: ic, im
      call ensure_computed()
      call check(error, ok_case(ic, im), trim(msg_case(ic, im)))
   end subroutine run_case

   subroutine ensure_computed()
      integer :: im, dev
      if (computed) return
      dev = trc_bind_device(0)
      ok_case = .false.
      msg_case = "not computed"
      do im = 1, NUMOL
         call compute_molecule(im)
      end do
      call compute_closed_shell()
      computed = .true.
   end subroutine ensure_computed

   subroutine say(passed, text)
      !! Prints a case's outcome so a run shows the measured numbers
      logical, intent(in) :: passed
      character(len=*), intent(in) :: text
      print "(a,l1,a,a)", "  check_uccsd_ints ", passed, " ", text
   end subroutine say

   subroutine record(im, ic, passed, text)
      integer, intent(in) :: im, ic
      logical, intent(in) :: passed
      character(len=*), intent(in) :: text
      ok_case(ic, im) = passed
      msg_case(ic, im) = text
      call say(passed, text)
   end subroutine record

   function rel_diff(probe, ref) result(d)
      !! The worst |terco - pyscf| / max(|pyscf|, PROBE_FLOOR) of one probe vector
      real(dp), intent(in) :: probe(:), ref(:)
      real(dp) :: d
      integer :: k
      d = 0.0_dp
      do k = 1, size(ref)
         d = max(d, abs(probe(k) - ref(k))/max(abs(ref(k)), PROBE_FLOOR))
      end do
   end function rel_diff

   subroutine compute_molecule(im)
      !! UHF, the blocks, and every number the cases of radical `im` compare
      integer, intent(in) :: im

      type(trc_basis_t) :: bas, aux
      type(trc_pairlist_t) :: pl
      type(trc_scf_result_t) :: res
      type(trc_rimp2_result_t) :: mp
      type(trc_rimp2_options_t) :: mp_opts
      type(trc_uccsd_ints_t) :: ints, blocked
      type(trc_uccsd_amps_t) :: amps
      type(trc_linalg_t) :: la
      real(dp), allocatable :: cmo_c(:, :, :), eps_c(:, :), cstack(:, :), dip(:, :, :), rebuilt(:, :)
      integer :: nalpha, nbeta, nfz, nmo, ref_unit, noa, nob, nva, nvb, nacta, ib, s
      integer :: ref_noa, ref_nob, ref_nva, ref_nvb, ref_naux, ref_nfz
      real(dp) :: e_scf_ref, e_aa_ref, e_bb_ref, e_ab_ref, e_fixed_ref, e_aa, e_bb, e_ab, e_mp2_guess
      real(dp) :: dscf, d_parts, d_rimp2, d_guess, d_fixed, e_s, e_d, worst, b_mixed, blocking
      real(dp) :: worst_block(NBLOCK), worst_t(5), probe4(4), ref4(4), probe2(3), ref2(3)
      character(len=:), allocatable :: label
      logical :: ok, supported, sizes_ok

      label = trim(UMOL_LABEL(im))//": "
      nfz = UMOL_NFROZEN(im)
      call load_open_shell(im, bas, aux, pl, nalpha, nbeta, supported)
      if (.not. supported) then
         ! Same self-skip convention as check_rccsd_ints (SKIP_REGULAR_EXPRESSION in CMake).
         print "(a)", "SKIP check_uccsd_ints: this build's density-fitting kernels stop below the cc-pVDZ-RIFIT shells"
         stop 0
      end if
      nmo = bas%nao_sph
      call run_uhf(bas, nalpha, nbeta, res)

      call out_build(ints, nfz, 0)
      call out_build(blocked, nfz, 20)
      noa = ints%spin(UCCSD_ALPHA)%no
      nva = ints%spin(UCCSD_ALPHA)%nv
      nob = ints%spin(UCCSD_BETA)%no
      nvb = ints%spin(UCCSD_BETA)%nv
      nacta = noa + nva

      call ref_require(trim(UMOL_REF(im)), ref_unit)
      call ref_read_int(ref_unit, "NOA", ref_noa)
      call ref_read_int(ref_unit, "NOB", ref_nob)
      call ref_read_int(ref_unit, "NVA", ref_nva)
      call ref_read_int(ref_unit, "NVB", ref_nvb)
      call ref_read_int(ref_unit, "NAUX", ref_naux)
      call ref_read_int(ref_unit, "NFROZEN", ref_nfz)
      call ref_read_real(ref_unit, "E_SCF", e_scf_ref)
      call ref_read_real(ref_unit, "E_MP2_AA", e_aa_ref)
      call ref_read_real(ref_unit, "E_MP2_BB", e_bb_ref)
      call ref_read_real(ref_unit, "E_MP2_AB", e_ab_ref)
      call ref_read_real(ref_unit, "E_FIXED", e_fixed_ref)
      sizes_ok = ref_noa == noa .and. ref_nob == nob .and. ref_nva == nva .and. ref_nvb == nvb .and. &
                 ref_naux == ints%naux .and. ref_nfz == ints%nfrozen

      ! ---- E_SCF: the same UHF state as pyscf's -------------------------------
      dscf = abs(res%energy - e_scf_ref)
      ok = res%converged .and. dscf < TOL_SCF
      call record(im, 1, ok, label//"E_SCF vs pyscf, |dE| = "//to_string(dscf, "es10.2")// &
                  trim(merge("                     ", "  (SCF NOT CONVERGED)", res%converged)))

      ! ---- UMP2 parts: pyscf, and trc_urimp2_run on the same orbitals ---------
      call ints%mp2_energy(e_aa, e_bb, e_ab)
      d_parts = max(abs(e_aa - e_aa_ref), abs(e_bb - e_bb_ref), abs(e_ab - e_ab_ref))
      allocate (cmo_c(bas%nao, bas%nao, 2), eps_c(bas%nao, 2))
      do s = 1, 2
         call rimp2_driver_mo_to_cart(bas, res%cmo(:, :, s), res%eps(:, s), cmo_c(:, :, s), eps_c(:, s))
      end do
      mp_opts%nfrozen = nfz
      call trc_urimp2_run(bas, aux, pl, nalpha, nbeta, cmo_c, eps_c, mp, opts=mp_opts)
      d_rimp2 = max(abs(e_ab - mp%e_os), abs(e_aa + e_bb - mp%e_ss))
      ok = len_trim(mp%message) == 0 .and. d_parts < TOL_MP2 .and. d_rimp2 < TOL_RIMP2 .and. sizes_ok
      call record(im, 2, ok, label//"UMP2 aa/bb/ab vs pyscf, worst "//to_string(d_parts, "es10.2")// &
                  "; os/ss vs trc_urimp2_run "//to_string(d_rimp2, "es10.2")//"; sizes "// &
                  trim(merge("match the reference ", "DIFFER from the ref ", sizes_ok))//trim(mp%message))

      ! ---- the MP2 guess and the energy functional at fixed amplitudes --------
      ! dipoles over the active orbitals of both spins stacked, alpha then beta, as the reference's
      allocate (cstack(nmo, nacta + nob + nvb), dip(nacta + nob + nvb, nacta + nob + nvb, 4))
      cstack(:, 1:nacta) = res%cmo(:, nfz + 1:nmo, 1)
      cstack(:, nacta + 1:) = res%cmo(:, nfz + 1:nmo, 2)
      call mo_dipoles(bas, pl, cstack, dip)
      call amps%init(noa, nob, nva, nvb)
      if (amps%status%has_error()) error stop "check_uccsd_ints: amps%init: "//amps%status%get_message()
      call uccsd_inter_mp2_guess(ints, amps, e_mp2_guess)
      if (amps%status%has_error()) error stop "check_uccsd_ints: mp2 guess: "//amps%status%get_message()
      d_guess = abs(e_mp2_guess - (e_aa + e_bb + e_ab))
      call fixed_t1(dip, 0, noa, ints%spin(UCCSD_ALPHA)%eps_o, ints%spin(UCCSD_ALPHA)%eps_v, amps%t1a)
      call fixed_t1(dip, nacta, nacta + nob, ints%spin(UCCSD_BETA)%eps_o, ints%spin(UCCSD_BETA)%eps_v, amps%t1b)
      call amps%push()
      call uccsd_inter_energy(ints, amps, e_s, e_d)
      if (amps%status%has_error()) error stop "check_uccsd_ints: energy: "//amps%status%get_message()
      d_fixed = abs(e_s + e_d - e_fixed_ref)

      if (.not. UMOL_PROBES(im)) then
         call ref_close(ref_unit)
         ok = d_fixed < TOL_MP2 .and. d_guess < TOL_ALGEBRA
         call record(im, 4, ok, label//"E(t1, t2) at fixed amplitudes vs pyscf "//to_string(d_fixed, "es10.2")// &
                     "; MP2 guess energy vs the blocks' UMP2 "//to_string(d_guess, "es10.2"))
         call finish()
         return
      end if

      ! ---- the block probes ----------------------------------------------------
      worst_block = 0.0_dp
      do ib = 1, NBLOCK
         call ref_read_vector(ref_unit, "P_"//trim(BLOCK_NAME(ib)), 4, ref4)
         select case (ib)
         case (1); probe4 = uprobe4(ints%spin(1)%oooo, BLOCK_SPACES(ib), dip, noa, nacta, nob)
         case (2); probe4 = uprobe4(ints%spin(1)%ooov, BLOCK_SPACES(ib), dip, noa, nacta, nob)
         case (3); probe4 = uprobe4(ints%spin(1)%oovv, BLOCK_SPACES(ib), dip, noa, nacta, nob)
         case (4); probe4 = uprobe4(ints%spin(1)%ovov, BLOCK_SPACES(ib), dip, noa, nacta, nob)
         case (5); probe4 = uprobe4(ints%spin(2)%oooo, BLOCK_SPACES(ib), dip, noa, nacta, nob)
         case (6); probe4 = uprobe4(ints%spin(2)%ooov, BLOCK_SPACES(ib), dip, noa, nacta, nob)
         case (7); probe4 = uprobe4(ints%spin(2)%oovv, BLOCK_SPACES(ib), dip, noa, nacta, nob)
         case (8); probe4 = uprobe4(ints%spin(2)%ovov, BLOCK_SPACES(ib), dip, noa, nacta, nob)
         case (9); probe4 = uprobe4(ints%oooo_ab, BLOCK_SPACES(ib), dip, noa, nacta, nob)
         case (10); probe4 = uprobe4(ints%ooov_ab, BLOCK_SPACES(ib), dip, noa, nacta, nob)
         case (11); probe4 = uprobe4(ints%ooov_ba, BLOCK_SPACES(ib), dip, noa, nacta, nob)
         case (12); probe4 = uprobe4(ints%oovv_ab, BLOCK_SPACES(ib), dip, noa, nacta, nob)
         case (13); probe4 = uprobe4(ints%oovv_ba, BLOCK_SPACES(ib), dip, noa, nacta, nob)
         case default; probe4 = uprobe4(ints%ovov_ab, BLOCK_SPACES(ib), dip, noa, nacta, nob)
         end select
         worst_block(ib) = rel_diff(probe4, ref4)
         print "(a,a,a,a,4es11.3)", "  check_uccsd_ints ", label, BLOCK_NAME(ib), " absolute probe diffs vs pyscf: ", &
            abs(probe4 - ref4)
      end do
      ok = all(worst_block < TOL_PROBE)
      worst = maxval(worst_block)
      call record(im, 3, ok, label//"14 block probes vs pyscf, worst relative (floor 0.1) "//to_string(worst, "es9.2")// &
                  " in "//trim(BLOCK_NAME(maxloc(worst_block, 1)))//"; per spin aa "// &
                  to_string(maxval(worst_block(1:4)), "es9.2")//", bb "//to_string(maxval(worst_block(5:8)), "es9.2")// &
                  ", mixed "//to_string(maxval(worst_block(9:14)), "es9.2"))

      ! ---- the amplitudes' probes (t1: the fixed recipe; t2: the MP2 guess) ----
      call ref_read_vector(ref_unit, "P_t1a", 3, ref2)
      probe2 = uprobe2(amps%t1a, "ov", dip, noa, nacta, nob)
      worst_t(1) = rel_diff(probe2, ref2)
      call ref_read_vector(ref_unit, "P_t1b", 3, ref2)
      probe2 = uprobe2(amps%t1b, "OV", dip, noa, nacta, nob)
      worst_t(2) = rel_diff(probe2, ref2)
      call ref_read_vector(ref_unit, "P_t2aa", 4, ref4)
      worst_t(3) = rel_diff(uprobe4(amps%t2aa, "oovv", dip, noa, nacta, nob), ref4)
      call ref_read_vector(ref_unit, "P_t2ab", 4, ref4)
      worst_t(4) = rel_diff(uprobe4(amps%t2ab, "oOvV", dip, noa, nacta, nob), ref4)
      call ref_read_vector(ref_unit, "P_t2bb", 4, ref4)
      worst_t(5) = rel_diff(uprobe4(amps%t2bb, "OOVV", dip, noa, nacta, nob), ref4)
      call ref_close(ref_unit)
      ok = all(worst_t < TOL_PROBE) .and. d_fixed < TOL_MP2 .and. d_guess < TOL_ALGEBRA
      call record(im, 4, ok, label//"probes vs pyscf t1a/t1b/t2aa/t2ab/t2bb "//to_string(worst_t(1), "es9.2")//" "// &
                  to_string(worst_t(2), "es9.2")//" "//to_string(worst_t(3), "es9.2")//" "// &
                  to_string(worst_t(4), "es9.2")//" "//to_string(worst_t(5), "es9.2")// &
                  "; E(t1, t2) at fixed amplitudes "//to_string(d_fixed, "es10.2")// &
                  "; MP2 guess energy vs the blocks' UMP2 "//to_string(d_guess, "es10.2"))

      ! ---- B reproduces the blocks, and blocking changes nothing --------------
      allocate (rebuilt(noa*nva, nob*nvb))
      rebuilt(:, :) = matmul(ints%spin(1)%b_ov, transpose(ints%spin(2)%b_ov))
      b_mixed = maxval(abs(rebuilt - reshape(ints%ovov_ab, [noa*nva, nob*nvb])))
      deallocate (rebuilt)
      allocate (rebuilt(nob*nob, nva*nva))
      rebuilt(:, :) = matmul(ints%spin(2)%b_oo, transpose(ints%spin(1)%b_vv))
      b_mixed = max(b_mixed, maxval(abs(rebuilt - reshape(ints%oovv_ba, [nob*nob, nva*nva]))))
      deallocate (rebuilt)
      blocking = max(maxval(abs(ints%spin(1)%b_vv - blocked%spin(1)%b_vv)), &
                     maxval(abs(ints%spin(2)%b_vv - blocked%spin(2)%b_vv)), &
                     maxval(abs(ints%ooov_ba - blocked%ooov_ba)), maxval(abs(ints%ovov_ab - blocked%ovov_ab)))
      ok = b_mixed < TOL_ALGEBRA .and. blocking < TOL_ALGEBRA
      call record(im, 5, ok, label//"ovov_ab from b_ov(a) b_ov(b), oovv_ba from b_oo(b) b_vv(a): "// &
                  to_string(b_mixed, "es9.2")//", aux blocks of 20 vs whole: "//to_string(blocking, "es9.2"))

      if (im == 1) then
         call frozen_core_case()
         call lean_case()
         call refusal_cases()
      end if
      call finish()

   contains

      subroutine finish()
         call amps%release()
         call ints%release()
         call blocked%release()
         call la%release()
         call pl%release()
         call aux%release()
         call bas%release()
      end subroutine finish

      subroutine out_build(target, nfrozen, aux_block)
         type(trc_uccsd_ints_t), intent(inout) :: target
         integer, intent(in) :: nfrozen, aux_block
         type(trc_uccsd_ints_options_t) :: bopts
         bopts%nalpha = nalpha
         bopts%nbeta = nbeta
         bopts%nfrozen = nfrozen
         bopts%aux_block = aux_block
         bopts%all_blocks = .true.
         call target%build(bas, aux, pl, res%cmo, res%eps, la, bopts)
         if (target%status%has_error()) error stop "check_uccsd_ints: build: "//target%status%get_message()
      end subroutine out_build

      subroutine frozen_core_case()
         !! The same orbitals with no frozen core: every frozen-core block is the all-electron block with the first
         !! occupied index of each spin dropped, and the all-electron UMP2 matches trc_urimp2_run's
         type(trc_uccsd_ints_t) :: all
         type(trc_rimp2_result_t) :: mp0
         type(trc_rimp2_options_t) :: op0
         real(dp) :: d_sub, d_mp2, a_aa, a_bb, a_ab, d_shift

         call out_build(all, 0, 0)
         d_sub = max(maxval(abs(ints%spin(1)%ovov - all%spin(1)%ovov(2:, :, 2:, :))), &
                     maxval(abs(ints%spin(2)%oooo - all%spin(2)%oooo(2:, 2:, 2:, 2:))), &
                     maxval(abs(ints%spin(2)%ooov - all%spin(2)%ooov(2:, 2:, 2:, :))), &
                     maxval(abs(ints%oooo_ab - all%oooo_ab(2:, 2:, 2:, 2:))), &
                     maxval(abs(ints%ooov_ab - all%ooov_ab(2:, 2:, 2:, :))), &
                     maxval(abs(ints%ooov_ba - all%ooov_ba(2:, 2:, 2:, :))), &
                     maxval(abs(ints%oovv_ab - all%oovv_ab(2:, 2:, :, :))), &
                     maxval(abs(ints%oovv_ba - all%oovv_ba(2:, 2:, :, :))), &
                     maxval(abs(ints%ovov_ab - all%ovov_ab(2:, :, 2:, :))), &
                     maxval(abs(ints%spin(1)%eps_o - all%spin(1)%eps_o(2:))))
         call all%mp2_energy(a_aa, a_bb, a_ab)
         op0%nfrozen = 0
         call trc_urimp2_run(bas, aux, pl, nalpha, nbeta, cmo_c, eps_c, mp0, opts=op0)
         d_mp2 = max(abs(a_ab - mp0%e_os), abs(a_aa + a_bb - mp0%e_ss))
         ! and freezing one orbital does move the energy (the comparison above is not of two identical numbers)
         d_shift = abs((a_aa + a_bb + a_ab) - (e_aa + e_bb + e_ab))
         ok_frozen = len_trim(mp0%message) == 0 .and. d_sub < TOL_ALGEBRA .and. d_mp2 < TOL_RIMP2 .and. &
                     d_shift > 1.0e-4_dp .and. all%nfrozen == 0 .and. all%spin(1)%no == noa + 1 .and. &
                     all%spin(2)%no == nob + 1
         msg_frozen = label//"frozen 1 blocks vs the all-electron sub-blocks "//to_string(d_sub, "es9.2")// &
                      "; all-electron UMP2 vs trc_urimp2_run "//to_string(d_mp2, "es9.2")// &
                      "; |E(frozen 0) - E(frozen 1)| "//to_string(d_shift, "es9.2")//" "//trim(mp0%message)
         call say(ok_frozen, trim(msg_frozen))
         call all%release()
      end subroutine frozen_core_case

      subroutine lean_case()
         !! The default options form the factors, ooov, ovov and the mixed ooov and ovov blocks, bitwise those of the
         !! full build (the same GEMMs), and leave oooo, oovv, oooo_ab, oovv_ab and oovv_ba unallocated
         type(trc_uccsd_ints_t) :: lean
         type(trc_uccsd_ints_options_t) :: lo
         real(dp) :: d
         logical :: absent
         integer :: sp

         lo%nalpha = nalpha
         lo%nbeta = nbeta
         lo%nfrozen = nfz
         call lean%build(bas, aux, pl, res%cmo, res%eps, la, lo)
         if (lean%status%has_error()) error stop "check_uccsd_ints: default build: "//lean%status%get_message()
         d = max(maxval(abs(lean%ooov_ab - ints%ooov_ab)), maxval(abs(lean%ooov_ba - ints%ooov_ba)), &
                 maxval(abs(lean%ovov_ab - ints%ovov_ab)))
         absent = .not. (allocated(lean%oooo_ab) .or. allocated(lean%oovv_ab) .or. allocated(lean%oovv_ba))
         do sp = 1, 2
            d = max(d, maxval(abs(lean%spin(sp)%ooov - ints%spin(sp)%ooov)), &
                    maxval(abs(lean%spin(sp)%ovov - ints%spin(sp)%ovov)), &
                    maxval(abs(lean%spin(sp)%b_oo - ints%spin(sp)%b_oo)), &
                    maxval(abs(lean%spin(sp)%b_ov - ints%spin(sp)%b_ov)), &
                    maxval(abs(lean%spin(sp)%b_vv - ints%spin(sp)%b_vv)))
            absent = absent .and. .not. (allocated(lean%spin(sp)%oooo) .or. allocated(lean%spin(sp)%oovv))
         end do
         ok_lean = d == 0.0_dp .and. absent .and. lean%stamp /= 0
         msg_lean = label//"default build against the full one: max |difference| of the blocks it holds "// &
                    to_string(d, "es9.2")//"; oooo, oovv and the mixed oooo, oovv "// &
                    trim(merge("not allocated", "ALLOCATED    ", absent))
         call say(ok_lean, trim(msg_lean))
         call lean%release()
      end subroutine lean_case

      subroutine refusal_cases()
         !! Each refusal returns its message and leaves nothing allocated; the energy refuses unbuilt integrals
         type(trc_uccsd_ints_t) :: r
         type(trc_uccsd_ints_options_t) :: ro
         type(trc_uccsd_amps_t) :: ra
         character(len=600) :: why
         real(dp), allocatable :: cshort(:, :, :), eshort(:, :)
         real(dp) :: es, ed, e3
         integer :: k

         why = ""
         ro = good_options()
         ro%has_ecp = .true.
         call r%build(bas, aux, pl, res%cmo, res%eps, la, ro)
         call note_refusal("an ECP", "ECP", r, why)
         ro = good_options()
         ro%nfrozen = -1
         call r%build(bas, aux, pl, res%cmo, res%eps, la, ro)
         call note_refusal("a negative frozen count", "frozen-core count", r, why)
         ro = good_options()
         ro%nfrozen = nbeta + 1
         call r%build(bas, aux, pl, res%cmo, res%eps, la, ro)
         call note_refusal("more frozen orbitals than beta electrons", "frozen-core count", r, why)
         ! a spin emptied while the other keeps two correlated electrons (one would be the uncorrelated case below)
         ro = good_options()
         ro%nalpha = nbeta + 2
         ro%nfrozen = nbeta
         call r%build(bas, aux, pl, res%cmo, res%eps, la, ro)
         call note_refusal("no active beta occupied orbital", "beta spin has no active occupied", r, why)
         ro = good_options()
         ro%nalpha = nbeta
         ro%nbeta = nbeta + 2
         ro%nfrozen = nbeta
         call r%build(bas, aux, pl, res%cmo, res%eps, la, ro)
         call note_refusal("no active alpha occupied orbital", "alpha spin has no active occupied", r, why)
         ro = good_options()
         ro%nalpha = nmo
         call r%build(bas, aux, pl, res%cmo, res%eps, la, ro)
         call note_refusal("no virtual orbital", "no virtual", r, why)
         allocate (cshort(nmo - 1, nmo - 1, 2), eshort(nmo - 1, 2))
         cshort = res%cmo(1:nmo - 1, 1:nmo - 1, :)
         eshort = res%eps(1:nmo - 1, :)
         call r%build(bas, aux, pl, cshort, eshort, la, good_options())
         call note_refusal("orbitals of the wrong size", "sized by the basis", r, why)
         call r%build(bas, aux, pl, res%cmo(:, :, 1:1), res%eps(:, 1:1), la, good_options())
         call note_refusal("one spin's orbitals only", "sized by the basis", r, why)
         ! one correlated electron (alpha), and one (beta) with the spins' counts exchanged: not a refusal, the spaces
         ! and the stamp only, no array, and an MP2 energy of exactly zero
         do k = 1, 2
            ro = good_options()
            ro%nalpha = merge(nbeta + 1, nbeta, k == 1)
            ro%nbeta = merge(nbeta, nbeta + 1, k == 1)
            ro%nfrozen = nbeta
            call r%build(bas, aux, pl, res%cmo, res%eps, la, ro)
            call r%mp2_energy(es, ed, e3)
            if (r%status%has_error() .or. r%stamp == 0 .or. .not. r%uncorrelated() .or. &
                allocated(r%spin(1)%ovov) .or. allocated(r%spin(2)%b_vv) .or. allocated(r%spin(1)%eps_o) .or. &
                allocated(r%spin(2)%eps_o) .or. allocated(r%ovov_ab) .or. r%spin(1)%no /= merge(1, 0, k == 1) .or. &
                r%spin(2)%no /= merge(0, 1, k == 1) .or. r%spin(1)%nv /= nmo - ro%nalpha .or. &
                es /= 0.0_dp .or. ed /= 0.0_dp .or. e3 /= 0.0_dp) then
               why = trim(why)//" [one correlated electron (case "//to_string(k)//") not built empty with zero MP2: "// &
                     r%status%get_message()//"]"
            end if
         end do
         call r%release()
         ! the energy and the guess refuse integrals that were never built, and amplitudes of other sizes
         call ra%init(noa, nob, nva, nvb)
         call uccsd_inter_energy(r, ra, es, ed)
         if (.not. ra%status%has_error()) then
            why = trim(why)//" [energy over unbuilt integrals not refused]"
         else if (index(ra%status%get_message(), "before the integrals") == 0) then
            why = trim(why)//" [energy over unbuilt integrals refused for another reason]"
         end if
         call ra%init(noa + 1, nob, nva, nvb)
         call uccsd_inter_mp2_guess(ints, ra, es)
         if (.not. ra%status%has_error()) then
            why = trim(why)//" [mp2 guess with mis-sized amplitudes not refused]"
         else if (index(ra%status%get_message(), "differ in") == 0) then
            why = trim(why)//" [mp2 guess with mis-sized amplitudes refused for another reason]"
         end if
         call ra%release()
         ok_refusals = len_trim(why) == 0
         msg_refusals = "every refusal returns its own message and allocates nothing"
         if (.not. ok_refusals) msg_refusals = "refusals:"//trim(why)
         call say(ok_refusals, trim(msg_refusals))
      end subroutine refusal_cases

      function good_options() result(o)
         type(trc_uccsd_ints_options_t) :: o
         o%nalpha = nalpha
         o%nbeta = nbeta
         o%nfrozen = nfz
      end function good_options

   end subroutine compute_molecule

   subroutine note_refusal(what, keyword, r, why)
      !! Appends to `why` unless `r%status` carries `keyword` and `r` holds nothing
      character(len=*), intent(in) :: what, keyword
      type(trc_uccsd_ints_t), intent(in) :: r
      character(len=*), intent(inout) :: why
      logical :: good
      good = r%status%has_error()
      if (good) good = index(r%status%get_message(), keyword) > 0
      if (good) good = .not. allocated(r%spin(1)%ovov) .and. .not. allocated(r%spin(2)%b_vv) .and. &
                       .not. allocated(r%spin(1)%eps_o) .and. .not. allocated(r%ovov_ab) .and. r%stamp == 0
      if (.not. good) why = trim(why)//" ["//what//" not refused with '"//keyword//"']"
   end subroutine note_refusal

   subroutine compute_closed_shell()
      !! Water's RHF orbitals given to the unrestricted type as both spins: every per-spin block and factor equals
      !! the restricted one, every mixed block its same-spin counterpart, the UMP2 parts add up to the RMP2 energy
      !! (with e_aa = e_bb), the MP2 guess is the restricted t2 (t2ab) and its antisymmetrised form (t2aa, t2bb),
      !! and E(t1, t2) at a nonzero t1 equals the restricted functional's.
      type(trc_basis_t) :: bas, aux
      type(trc_pairlist_t) :: pl
      type(trc_scf_result_t) :: res
      type(trc_rccsd_ints_t) :: rints
      type(trc_rccsd_ints_options_t) :: ropts
      type(trc_uccsd_ints_t) :: uints
      type(trc_uccsd_ints_options_t) :: uopts
      type(trc_rccsd_amps_t) :: ramps
      type(trc_rccsd_scratch_t) :: scr
      type(trc_uccsd_amps_t) :: uamps
      type(trc_linalg_t) :: la
      integer, allocatable :: zint(:)
      real(dp), allocatable :: cmo2(:, :, :), eps2(:, :)
      integer :: nocc, nmo, s, i, a, no, nv
      real(dp) :: d_spin, d_mixed, d_mp2, d_t2, d_energy, e_aa, e_bb, e_ab, e_r, e_rs, e_rd, e_us, e_ud, e_u
      logical :: supported

      call load_molecule(1, bas, aux, pl, zint, nocc, supported)
      if (.not. supported) return
      nmo = bas%nao_sph
      call run_scf(bas, nocc, res)
      ropts%nalpha = nocc
      ropts%nbeta = nocc
      ropts%nfrozen = 1
      call rints%build(bas, aux, pl, res%cmo(:, :, 1), res%eps(:, 1), la, ropts)
      if (rints%status%has_error()) error stop "check_uccsd_ints: restricted build: "//rints%status%get_message()
      allocate (cmo2(nmo, nmo, 2), eps2(nmo, 2))
      do s = 1, 2
         cmo2(:, :, s) = res%cmo(:, :, 1)
         eps2(:, s) = res%eps(:, 1)
      end do
      uopts%nalpha = nocc
      uopts%nbeta = nocc
      uopts%nfrozen = 1
      uopts%all_blocks = .true.
      call uints%build(bas, aux, pl, cmo2, eps2, la, uopts)
      if (uints%status%has_error()) error stop "check_uccsd_ints: unrestricted build: "//uints%status%get_message()
      no = rints%no
      nv = rints%nv

      d_spin = 0.0_dp
      do s = 1, 2
         d_spin = max(d_spin, maxval(abs(uints%spin(s)%oooo - rints%oooo)), maxval(abs(uints%spin(s)%ooov - rints%ooov)), &
                      maxval(abs(uints%spin(s)%oovv - rints%oovv)), maxval(abs(uints%spin(s)%ovov - rints%ovov)), &
                      maxval(abs(uints%spin(s)%b_oo - rints%b_oo)), maxval(abs(uints%spin(s)%b_ov - rints%b_ov)), &
                      maxval(abs(uints%spin(s)%b_vv - rints%b_vv)), maxval(abs(uints%spin(s)%eps_v - rints%eps_v)))
      end do
      d_mixed = max(maxval(abs(uints%oooo_ab - rints%oooo)), maxval(abs(uints%ooov_ab - rints%ooov)), &
                    maxval(abs(uints%ooov_ba - rints%ooov)), maxval(abs(uints%oovv_ab - rints%oovv)), &
                    maxval(abs(uints%oovv_ba - rints%oovv)), maxval(abs(uints%ovov_ab - rints%ovov)))
      call uints%mp2_energy(e_aa, e_bb, e_ab)
      e_r = rints%mp2_energy()
      d_mp2 = max(abs(e_aa + e_bb + e_ab - e_r), abs(e_aa - e_bb))

      ! the MP2 guesses, then one nonzero t1 in both: t1(i,a) = 0.01 sin(i + 2a)
      call ramps%init(no, nv)
      call scr%init(rints)
      call rccsd_inter_mp2_guess(rints, ramps, scr, e_rd)
      call uamps%init(no, no, nv, nv)
      call uccsd_inter_mp2_guess(uints, uamps, e_ud)
      d_t2 = max(maxval(abs(uamps%t2ab - ramps%t2)), &
                 maxval(abs(uamps%t2aa - (ramps%t2 - reshape(ramps%t2, shape(ramps%t2), order=[1, 2, 4, 3])))), &
                 maxval(abs(uamps%t2bb - uamps%t2aa)), abs(e_ud - e_rd))
      do a = 1, nv
         do i = 1, no
            ramps%t1(i, a) = 0.01_dp*sin(real(i + 2*a, dp))
         end do
      end do
      uamps%t1a = ramps%t1
      uamps%t1b = ramps%t1
      call ramps%push()
      call uamps%push()
      call rccsd_inter_energy(ramps, scr, e_rs, e_rd)
      call uccsd_inter_energy(uints, uamps, e_us, e_ud)
      e_u = e_us + e_ud
      d_energy = max(abs(e_u - (e_rs + e_rd)), abs(e_us - e_rs))

      ok_closed = .not. scr%status%has_error() .and. .not. uamps%status%has_error() .and. &
                  d_spin < TOL_ALGEBRA .and. d_mixed < TOL_ALGEBRA .and. d_mp2 < TOL_ALGEBRA .and. &
                  d_t2 < TOL_ALGEBRA .and. d_energy < TOL_ALGEBRA .and. abs(e_rs) > 1.0e-6_dp
      msg_closed = "water, RHF orbitals as both spins: per-spin vs restricted "//to_string(d_spin, "es9.2")// &
                   ", mixed vs restricted "//to_string(d_mixed, "es9.2")//", UMP2 vs RMP2 (and aa vs bb) "// &
                   to_string(d_mp2, "es9.2")//", MP2 guess vs restricted t2 "//to_string(d_t2, "es9.2")// &
                   ", E(t1, t2) vs restricted "//to_string(d_energy, "es9.2")//" (singles part "// &
                   to_string(e_rs, "es10.3")//")"
      call say(ok_closed, trim(msg_closed))
      call uamps%release()
      call ramps%release()
      call scr%release()
      call uints%release()
      call rints%release()
      call la%release()
      call pl%release()
      call aux%release()
      call bas%release()
   end subroutine compute_closed_shell

end module check_uccsd_ints_suite

program check_uccsd_ints
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite
   use check_uccsd_ints_suite, only: collect_check_uccsd_ints
   implicit none
   integer :: stat
   stat = 0
   call run_testsuite(collect_check_uccsd_ints, error_unit, stat, parallel=.false.)
   if (stat > 0) then
      write (error_unit, "(i0, a)") stat, " test(s) failed"
      error stop 1
   end if
end program check_uccsd_ints
