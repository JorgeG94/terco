module check_uccsd_run_suite
   !!
   !! The open-shell RI-CCSD amplitude iteration (src/post_hf/ccsd/trc_uccsd_dress, _ladder, _update, _diis and
   !! _driver) on a UHF reference: NH2 (frozen 1) and a Cs HO2 (frozen 2) with every probe, triplet O2 (frozen 2) by
   !! its energies; cc-pVDZ with cc-pVDZ-RIFIT, spherical. pyscf never runs here: the anchors are
   !! test/pyscf_refs/uccsd_ints_<molecule>.ref (generate.py's gen_uccsd_ints).
   !!
   !! Per radical:
   !!   1 ONE update from the fixed amplitudes (t2 the MP2 guess, t1 the dipole recipe of uccsd_test_support)
   !!     against pyscf: the probes of all five new blocks (P_*_new) and the energy of the new amplitudes
   !!     (E_UPDATE1); O2, whose reference has energies only, by E_UPDATE1
   !!   2 the same update against the dense spin-orbital oracle (test/uccsd_oracle.F90) block by block, and the
   !!     same update with ladder chunks of 1 and 3 virtuals against the default chunk
   !!   3 the converged E_CCSD against pyscf's E_CCSD_CORR, with DIIS
   !!   4 the same run without DIIS reaches the same energy
   !!   5 end to end: (T) at the converged amplitudes of 3 (the default routine of the build) against pyscf's E_T,
   !!     and E_SCF + E_CCSD + E(T) against its E_CCSD_T (pyscf's (T) at ITS converged amplitudes, so this also
   !!     carries the amplitudes' convergence error into (T))
   !! Then, on NH2 at the fixed amplitudes:
   !!   - the dressed factors btoo and btvo against the direct transformation (1 - T^T) B (1 + T) of the oracle;
   !!   - the three ladders against host loops over the directly dressed b_vv, at chunks 0 (default), 1 and 5;
   !!   - the iteration cap and a NaN start, each reported as not converged;
   !!   - the refusals under the capped free-memory hook, at the amplitudes and at the update;
   !!   - the bytes the update and the DIIS history ask the device for are those of the arrays they map, and the
   !!     DIIS history on the host (forced, and chosen by the driver under a cap the device history does not fit)
   !!     converges to the device history's energy in as many iterations.
   !! And water (closed shell) through the unrestricted types with the RHF orbitals for both spins: one update
   !! from the MP2 guess and a nonzero t1 equals the restricted update (t2ab = t2, t1a = t1b = t1,
   !! t2aa = t2bb = t2 - t2(i,j,b,a)), and the converged energy equals the restricted one.
   !!
   use pic_types, only: dp, int64
   use pic_strings, only: to_string
   use pic_timer, only: timer_type
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use trc_api, only: trc_basis_t, trc_pairlist_t, trc_bind_device
   use trc_scf_driver, only: trc_scf_result_t
   use trc_rccsd_ints, only: trc_rccsd_ints_t, trc_rccsd_ints_options_t
   use trc_rccsd_inter, only: trc_rccsd_amps_t, rccsd_inter_mp2_guess
   use trc_rccsd_update, only: trc_rccsd_update_t
   use trc_rccsd_driver, only: trc_rccsd_options_t, trc_rccsd_result_t, trc_rccsd_run
   use trc_uccsd_ints, only: trc_uccsd_ints_t, trc_uccsd_ints_options_t, UCCSD_ALPHA, UCCSD_BETA
   use trc_uccsd_inter, only: trc_uccsd_amps_t, uccsd_inter_energy, uccsd_inter_mp2_guess
   use trc_uccsd_update, only: trc_uccsd_update_t, uccsd_update_bytes
   use trc_uccsd_diis, only: trc_uccsd_diis_t, uccsd_diis_history_bytes
   use trc_uccsd_dress, only: trc_uccsd_dspin_t
   use trc_uccsd_ladder, only: trc_uccsd_ladder_t, uccsd_ladder_same, uccsd_ladder_mixed
   use trc_uccsd_driver, only: trc_uccsd_options_t, trc_uccsd_state_t, trc_uccsd_solve
   use trc_uccsd_triples, only: uccsd_triples_run
   use trc_error, only: error_t
   use trc_linalg, only: trc_linalg_t
   use rccsd_test_support, only: TOL_PROBE, PROBE_FLOOR, load_molecule, run_scf, mo_dipoles
   use uccsd_test_support, only: NUMOL, UMOL_LABEL, UMOL_REF, UMOL_NFROZEN, UMOL_PROBES, load_open_shell, run_uhf, &
                                 uprobe2, uprobe4, fixed_t1
   use uccsd_oracle, only: oracle_update, oracle_bt
   use pyscf_ref_io, only: ref_require, ref_close
   implicit none
   private
   public :: collect_check_uccsd_run

   integer, parameter :: NCASE = 5
   real(dp), parameter :: TOL_ENERGY = 1.0e-10_dp      !! E_UPDATE1 and the converged E_CCSD against pyscf, absolute
   real(dp), parameter :: TOL_HOST = 1.0e-11_dp        !! the device against the host oracle and loops, max abs
   real(dp), parameter :: TOL_CHUNK = 1.0e-13_dp       !! one update at another ladder chunk, max abs (round-off)
   real(dp), parameter :: TOL_DIIS_ENERGY = 1.0e-10_dp !! with and without DIIS
   real(dp), parameter :: TOL_CLOSED = 1.0e-12_dp      !! the closed shell, unrestricted against restricted, one update
   real(dp), parameter :: TOL_CLOSED_E = 1.0e-10_dp    !! the closed shell, converged energies
   real(dp), parameter :: TOL_T_CONV = 3.0e-12_dp
   !! E(T) at the converged amplitudes against pyscf's: check_rccsd_triples' TOL_PYSCF_CONV
   real(dp), parameter :: TOL_T_TOTAL = 3.0e-11_dp
   !! the CCSD(T) total energy against pyscf's: check_rccsd_triples' TOL_PYSCF_TOTAL

   logical :: computed = .false.
   logical :: ok_case(NCASE, NUMOL)
   character(len=700) :: msg_case(NCASE, NUMOL)
   logical :: ok_dress = .false., ok_ladder = .false., ok_fail = .false., ok_memory = .false., ok_closed = .false.
   logical :: ok_host = .false.
   character(len=900) :: msg_host = "not run"
   character(len=700) :: msg_dress = "not run", msg_ladder = "not run", msg_fail = "not run", msg_memory = "not run", &
                         msg_closed = "not run"

contains

   subroutine collect_check_uccsd_run(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("nh2: one update vs pyscf probes and E_UPDATE1", nh2_update), &
                  new_unittest("nh2: one update vs the spin-orbital oracle, ladder chunks", nh2_oracle), &
                  new_unittest("nh2: converged E_CCSD vs pyscf", nh2_converged), &
                  new_unittest("nh2: DIIS on and off, same fixed point", nh2_diis), &
                  new_unittest("nh2: (T) at the converged amplitudes and the CCSD(T) total vs pyscf", nh2_triples), &
                  new_unittest("ho2: one update vs pyscf probes and E_UPDATE1", ho2_update), &
                  new_unittest("ho2: one update vs the spin-orbital oracle, ladder chunks", ho2_oracle), &
                  new_unittest("ho2: converged E_CCSD vs pyscf", ho2_converged), &
                  new_unittest("ho2: DIIS on and off, same fixed point", ho2_diis), &
                  new_unittest("ho2: (T) at the converged amplitudes and the CCSD(T) total vs pyscf", ho2_triples), &
                  new_unittest("o2 triplet: one update, E_UPDATE1 vs pyscf", o2_update), &
                  new_unittest("o2 triplet: one update vs the spin-orbital oracle, ladder chunks", o2_oracle), &
                  new_unittest("o2 triplet: converged E_CCSD vs pyscf", o2_converged), &
                  new_unittest("o2 triplet: DIIS on and off, same fixed point", o2_diis), &
                  new_unittest("o2 triplet: (T) at the converged amplitudes and the CCSD(T) total vs pyscf", o2_triples), &
                  new_unittest("nh2: dressed factors vs the direct transformation", dressing), &
                  new_unittest("nh2: three ladders vs host loops, any chunk", ladders), &
                  new_unittest("nh2: iteration cap and NaN start are not converged", failures), &
                  new_unittest("nh2: refusals under the free-memory cap", memory), &
                  new_unittest("nh2: memory formulas and the DIIS history on the host", host_diis), &
                  new_unittest("water closed shell: unrestricted = restricted", closed_shell) &
                  ]
   end subroutine collect_check_uccsd_run

   subroutine nh2_update(error)
      !! One wrapper per case: a unittest must not depend on which ran before it.
      type(error_type), allocatable, intent(out) :: error
      call run_case(error, 1, 1)
   end subroutine nh2_update

   subroutine nh2_oracle(error)
      type(error_type), allocatable, intent(out) :: error
      call run_case(error, 2, 1)
   end subroutine nh2_oracle

   subroutine nh2_converged(error)
      type(error_type), allocatable, intent(out) :: error
      call run_case(error, 3, 1)
   end subroutine nh2_converged

   subroutine nh2_diis(error)
      type(error_type), allocatable, intent(out) :: error
      call run_case(error, 4, 1)
   end subroutine nh2_diis

   subroutine nh2_triples(error)
      type(error_type), allocatable, intent(out) :: error
      call run_case(error, 5, 1)
   end subroutine nh2_triples

   subroutine ho2_triples(error)
      type(error_type), allocatable, intent(out) :: error
      call run_case(error, 5, 2)
   end subroutine ho2_triples

   subroutine o2_triples(error)
      type(error_type), allocatable, intent(out) :: error
      call run_case(error, 5, 3)
   end subroutine o2_triples

   subroutine ho2_update(error)
      type(error_type), allocatable, intent(out) :: error
      call run_case(error, 1, 2)
   end subroutine ho2_update

   subroutine ho2_oracle(error)
      type(error_type), allocatable, intent(out) :: error
      call run_case(error, 2, 2)
   end subroutine ho2_oracle

   subroutine ho2_converged(error)
      type(error_type), allocatable, intent(out) :: error
      call run_case(error, 3, 2)
   end subroutine ho2_converged

   subroutine ho2_diis(error)
      type(error_type), allocatable, intent(out) :: error
      call run_case(error, 4, 2)
   end subroutine ho2_diis

   subroutine o2_update(error)
      type(error_type), allocatable, intent(out) :: error
      call run_case(error, 1, 3)
   end subroutine o2_update

   subroutine o2_oracle(error)
      type(error_type), allocatable, intent(out) :: error
      call run_case(error, 2, 3)
   end subroutine o2_oracle

   subroutine o2_converged(error)
      type(error_type), allocatable, intent(out) :: error
      call run_case(error, 3, 3)
   end subroutine o2_converged

   subroutine o2_diis(error)
      type(error_type), allocatable, intent(out) :: error
      call run_case(error, 4, 3)
   end subroutine o2_diis

   subroutine dressing(error)
      type(error_type), allocatable, intent(out) :: error
      call ensure_computed()
      call check(error, ok_dress, trim(msg_dress))
   end subroutine dressing

   subroutine ladders(error)
      type(error_type), allocatable, intent(out) :: error
      call ensure_computed()
      call check(error, ok_ladder, trim(msg_ladder))
   end subroutine ladders

   subroutine failures(error)
      type(error_type), allocatable, intent(out) :: error
      call ensure_computed()
      call check(error, ok_fail, trim(msg_fail))
   end subroutine failures

   subroutine memory(error)
      type(error_type), allocatable, intent(out) :: error
      call ensure_computed()
      call check(error, ok_memory, trim(msg_memory))
   end subroutine memory

   subroutine host_diis(error)
      type(error_type), allocatable, intent(out) :: error
      call ensure_computed()
      call check(error, ok_host, trim(msg_host))
   end subroutine host_diis

   subroutine closed_shell(error)
      type(error_type), allocatable, intent(out) :: error
      call ensure_computed()
      call check(error, ok_closed, trim(msg_closed))
   end subroutine closed_shell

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
      print "(a,l1,a,a)", "  check_uccsd_run ", passed, " ", text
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

   subroutine seek(u, tag, rest)
      !! The rest of the line of `tag` in the open reference file, searched from its start (the reader of pyscf_ref_io
      !! is sequential and this check reads a few tags out of order)
      integer, intent(in) :: u
      character(len=*), intent(in) :: tag
      character(len=*), intent(out) :: rest
      character(len=512) :: line
      integer :: stat, n
      rewind (u)
      n = len_trim(tag)
      do
         read (u, "(a)", iostat=stat) line
         if (stat /= 0) error stop "check_uccsd_run: tag "//trim(tag)//" not in the reference"
         if (line(1:n + 1) == tag(1:n)//" ") exit
      end do
      rest = adjustl(line(n + 1:))
   end subroutine seek

   function seek_real(u, tag) result(x)
      integer, intent(in) :: u
      character(len=*), intent(in) :: tag
      real(dp) :: x
      character(len=512) :: rest
      call seek(u, tag, rest)
      read (rest, *) x
   end function seek_real

   subroutine seek_vector(u, tag, v)
      integer, intent(in) :: u
      character(len=*), intent(in) :: tag
      real(dp), intent(out) :: v(:)
      character(len=512) :: rest
      integer :: m
      call seek(u, tag, rest)
      read (rest, *) m
      if (m /= size(v)) error stop "check_uccsd_run: length mismatch at "//trim(tag)
      read (u, *) v
   end subroutine seek_vector

   function tight_options() result(opts)
      !! The tight options of the converged runs (check_rccsd_run's)
      type(trc_uccsd_options_t) :: opts
      opts%conv_energy = 1.0e-12_dp
      opts%conv_amplitude = 1.0e-10_dp
      opts%max_iterations = 200
   end function tight_options

   function ieee_nan() result(x)
      !! A quiet NaN without a compile-time constant folding it away
      use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
      real(dp) :: x
      x = ieee_value(1.0_dp, ieee_quiet_nan)
   end function ieee_nan

   subroutine compute_molecule(im)
      !! UHF, the integrals, the fixed amplitudes and every number the cases of radical `im` compare
      integer, intent(in) :: im

      type(trc_basis_t) :: bas, aux
      type(trc_pairlist_t) :: pl
      type(trc_scf_result_t) :: res
      type(trc_uccsd_ints_t) :: ints
      type(trc_uccsd_ints_options_t) :: bopts
      type(trc_uccsd_amps_t) :: amps, newamps, other
      type(trc_uccsd_update_t) :: upd, upd_c
      type(trc_uccsd_state_t) :: st_diis, st_plain
      type(trc_uccsd_options_t) :: opts
      type(trc_linalg_t) :: la
      type(timer_type) :: clock
      real(dp), allocatable :: cstack(:, :), dip(:, :, :)
      real(dp), allocatable :: o1a(:, :), o1b(:, :), o2aa(:, :, :, :), o2ab(:, :, :, :), o2bb(:, :, :, :)
      integer :: nalpha, nbeta, nfz, nmo, ref_unit, noa, nob, nva, nvb, nacta, k, chunks(2)
      real(dp) :: e_mp2, es, ed, e_upd_ref, e_conv_ref, d_upd, worst_t(5), ref2(3), ref4(4), d_or(5), d_chunk, de
      real(dp) :: t_diis, t_plain, e_scf_ref, e_t_ref, e_ccsd_t_ref, e_t, d_t, d_total
      type(error_t) :: tstat
      character(len=:), allocatable :: label
      character(len=9), parameter :: NEWTAG(5) = [character(len=9) :: "t1a_new", "t1b_new", "t2aa_new", "t2ab_new", &
                                                   "t2bb_new"]
      logical :: ok, supported

      label = trim(UMOL_LABEL(im))//": "
      nfz = UMOL_NFROZEN(im)
      call load_open_shell(im, bas, aux, pl, nalpha, nbeta, supported)
      if (.not. supported) then
         ! Same self-skip convention as check_uccsd_ints (SKIP_REGULAR_EXPRESSION in CMake).
         print "(a)", "SKIP check_uccsd_run: this build's density-fitting kernels stop below the cc-pVDZ-RIFIT shells"
         stop 0
      end if
      nmo = bas%nao_sph
      call run_uhf(bas, nalpha, nbeta, res)
      bopts%nalpha = nalpha
      bopts%nbeta = nbeta
      bopts%nfrozen = nfz
      call ints%build(bas, aux, pl, res%cmo, res%eps, la, bopts)
      if (ints%status%has_error()) error stop "check_uccsd_run: build: "//ints%status%get_message()
      noa = ints%spin(UCCSD_ALPHA)%no
      nva = ints%spin(UCCSD_ALPHA)%nv
      nob = ints%spin(UCCSD_BETA)%no
      nvb = ints%spin(UCCSD_BETA)%nv
      nacta = noa + nva

      ! the fixed amplitudes of gen_uccsd_ints: t2 the MP2 guess, t1 the dipole recipe
      allocate (cstack(nmo, nacta + nob + nvb), dip(nacta + nob + nvb, nacta + nob + nvb, 4))
      cstack(:, 1:nacta) = res%cmo(:, nfz + 1:nmo, 1)
      cstack(:, nacta + 1:) = res%cmo(:, nfz + 1:nmo, 2)
      call mo_dipoles(bas, pl, cstack, dip)
      call amps%init(noa, nob, nva, nvb)
      call newamps%init(noa, nob, nva, nvb)
      call other%init(noa, nob, nva, nvb)
      call uccsd_inter_mp2_guess(ints, amps, e_mp2)
      call fixed_t1(dip, 0, noa, ints%spin(UCCSD_ALPHA)%eps_o, ints%spin(UCCSD_ALPHA)%eps_v, amps%t1a)
      call fixed_t1(dip, nacta, nacta + nob, ints%spin(UCCSD_BETA)%eps_o, ints%spin(UCCSD_BETA)%eps_v, amps%t1b)
      call amps%push()

      ! ---- 1: one update against pyscf -----------------------------------------
      call upd%init(ints, 0, 0_int64)
      if (upd%status%has_error()) error stop "check_uccsd_run: update init: "//upd%status%get_message()
      call upd%step(ints, amps, newamps, la)
      if (upd%status%has_error()) error stop "check_uccsd_run: step: "//upd%status%get_message()
      call newamps%pull()
      call uccsd_inter_energy(ints, newamps, es, ed)
      call ref_require(trim(UMOL_REF(im)), ref_unit)
      e_upd_ref = seek_real(ref_unit, "E_UPDATE1")
      e_conv_ref = seek_real(ref_unit, "E_CCSD_CORR")
      e_scf_ref = seek_real(ref_unit, "E_SCF")
      e_t_ref = seek_real(ref_unit, "E_T")
      e_ccsd_t_ref = seek_real(ref_unit, "E_CCSD_T")
      d_upd = abs(es + ed - e_upd_ref)
      if (UMOL_PROBES(im)) then
         do k = 1, 5
            if (k <= 2) then
               call seek_vector(ref_unit, "P_"//trim(NEWTAG(k)), ref2)
               if (k == 1) worst_t(k) = rel_diff(uprobe2(newamps%t1a, "ov", dip, noa, nacta, nob), ref2)
               if (k == 2) worst_t(k) = rel_diff(uprobe2(newamps%t1b, "OV", dip, noa, nacta, nob), ref2)
            else
               call seek_vector(ref_unit, "P_"//trim(NEWTAG(k)), ref4)
               if (k == 3) worst_t(k) = rel_diff(uprobe4(newamps%t2aa, "oovv", dip, noa, nacta, nob), ref4)
               if (k == 4) worst_t(k) = rel_diff(uprobe4(newamps%t2ab, "oOvV", dip, noa, nacta, nob), ref4)
               if (k == 5) worst_t(k) = rel_diff(uprobe4(newamps%t2bb, "OOVV", dip, noa, nacta, nob), ref4)
            end if
         end do
         ok = all(worst_t < TOL_PROBE) .and. d_upd < TOL_ENERGY
         call record(im, 1, ok, label//"one update: probes vs pyscf (relative, floor 0.1) t1a/t1b/t2aa/t2ab/t2bb "// &
                     to_string(worst_t(1), "es9.2")//" "//to_string(worst_t(2), "es9.2")//" "// &
                     to_string(worst_t(3), "es9.2")//" "//to_string(worst_t(4), "es9.2")//" "// &
                     to_string(worst_t(5), "es9.2")//"; E_UPDATE1 minus pyscf "//to_string(d_upd, "es9.2"))
      else
         call record(im, 1, d_upd < TOL_ENERGY, label//"one update: E_UPDATE1 minus pyscf "//to_string(d_upd, "es9.2"))
      end if
      call ref_close(ref_unit)

      ! ---- 2: the oracle, block by block, and the ladder's chunk ----------------
      allocate (o1a(noa, nva), o1b(nob, nvb), o2aa(noa, noa, nva, nva), o2ab(noa, nob, nva, nvb), &
                o2bb(nob, nob, nvb, nvb))
      call oracle_update(ints, amps%t1a, amps%t1b, amps%t2aa, amps%t2ab, amps%t2bb, o1a, o1b, o2aa, o2ab, o2bb)
      d_or = [maxval(abs(newamps%t1a - o1a)), maxval(abs(newamps%t1b - o1b)), maxval(abs(newamps%t2aa - o2aa)), &
              maxval(abs(newamps%t2ab - o2ab)), maxval(abs(newamps%t2bb - o2bb))]
      d_chunk = 0.0_dp
      chunks = [1, 3]
      do k = 1, 2
         call upd_c%init(ints, chunks(k), 0_int64)
         if (upd_c%status%has_error()) error stop "check_uccsd_run: chunk init: "//upd_c%status%get_message()
         call upd_c%step(ints, amps, other, la)
         call other%pull()
         d_chunk = max(d_chunk, maxval(abs(other%t1a - newamps%t1a)), maxval(abs(other%t1b - newamps%t1b)), &
                       maxval(abs(other%t2aa - newamps%t2aa)), maxval(abs(other%t2ab - newamps%t2ab)), &
                       maxval(abs(other%t2bb - newamps%t2bb)))
         call upd_c%release()
      end do
      ok = all(d_or < TOL_HOST) .and. d_chunk < TOL_CHUNK .and. maxval(abs(o2ab)) > 1.0e-3_dp .and. &
           maxval(abs(o1a)) > 1.0e-4_dp
      call record(im, 2, ok, label//"one update vs the spin-orbital oracle, max abs t1a/t1b/t2aa/t2ab/t2bb "// &
                  to_string(d_or(1), "es9.2")//" "//to_string(d_or(2), "es9.2")//" "//to_string(d_or(3), "es9.2")// &
                  " "//to_string(d_or(4), "es9.2")//" "//to_string(d_or(5), "es9.2")//" (default ladder chunk "// &
                  to_string(upd%lad%nch)//"); chunks 1 and 3 vs default "//to_string(d_chunk, "es9.2"))

      if (im == 1) then
         call dressing_case(ints, amps, upd, la)
         call ladder_case(ints, amps, la)
      end if
      call upd%release()

      ! ---- 3, 4: converged, with and without DIIS --------------------------------
      opts = tight_options()
      call clock%start()
      call trc_uccsd_solve(ints, opts, la, st_diis)
      call clock%stop()
      t_diis = clock%get_elapsed_time()
      de = abs(st_diis%result%e_ccsd - e_conv_ref)
      call record(im, 3, st_diis%result%converged .and. de < TOL_ENERGY, label//"converged = "// &
                  merge("T", "F", st_diis%result%converged)//" in "//to_string(st_diis%result%iterations)// &
                  " iterations (DIIS 8), E_CCSD(corr) "//to_string(st_diis%result%e_ccsd, "f20.14")//" minus pyscf "// &
                  to_string(de, "es9.2")//"; "//to_string(st_diis%result%seconds_iteration, "f8.4")// &
                  " s an iteration, run "//to_string(t_diis, "f7.2")//" s; T1 diagnostic "// &
                  to_string(st_diis%result%t1_diagnostic, "f9.6"))
      opts%diis_size = 0
      call clock%start()
      call trc_uccsd_solve(ints, opts, la, st_plain)
      call clock%stop()
      t_plain = clock%get_elapsed_time()
      de = abs(st_plain%result%e_ccsd - st_diis%result%e_ccsd)
      call record(im, 4, st_plain%result%converged .and. st_diis%result%converged .and. de < TOL_DIIS_ENERGY .and. &
                  st_diis%result%iterations <= st_plain%result%iterations, &
                  label//"DIIS 8: "//to_string(st_diis%result%iterations)//" iterations, no DIIS: "// &
                  to_string(st_plain%result%iterations)//" iterations ("// &
                  to_string(st_plain%result%seconds_iteration, "f8.4")//" s an iteration, run "// &
                  to_string(t_plain, "f7.2")//" s), energies differ by "//to_string(de, "es9.2")// &
                  ", DIIS restarts "//to_string(st_diis%result%diis_restarts))
      call st_plain%release()

      ! ---- 5: end to end, (T) at the converged amplitudes -------------------------
      e_t = 0.0_dp
      if (st_diis%result%converged) call uccsd_triples_run(ints, st_diis%amps, e_t, tstat)
      if (.not. st_diis%result%converged) then
         call record(im, 5, .false., label//"(T) not run: the RI-CCSD of case 3 did not converge")
      else if (tstat%has_error()) then
         call record(im, 5, .false., label//"(T) refused: "//tstat%get_message())
      else
         d_t = abs(e_t - e_t_ref)
         d_total = abs(res%energy + st_diis%result%e_ccsd + e_t - e_ccsd_t_ref)
         call record(im, 5, d_t < TOL_T_CONV .and. d_total < TOL_T_TOTAL, label//"E(T) "//to_string(e_t, "f18.14")// &
                     " minus pyscf "//to_string(d_t, "es9.2")//"; E_SCF minus pyscf "// &
                     to_string(abs(res%energy - e_scf_ref), "es9.2")//"; CCSD(T) total "// &
                     to_string(res%energy + st_diis%result%e_ccsd + e_t, "f20.12")//" minus pyscf "// &
                     to_string(d_total, "es9.2"))
      end if

      if (im == 1) then
         call failure_case(ints, la, st_diis)
         call memory_case(ints, la)
         call host_diis_case(ints, la, st_diis%result%e_ccsd, st_diis%result%iterations)
      end if
      call st_diis%release()
      call amps%release()
      call newamps%release()
      call other%release()
      call ints%release()
      call la%release()
      call pl%release()
      call aux%release()
      call bas%release()
   end subroutine compute_molecule

   subroutine dressing_case(ints, amps, upd, la)
      !! The dressed factors of the update just run at the fixed amplitudes against oracle_bt
      type(trc_uccsd_ints_t), intent(in) :: ints
      type(trc_uccsd_amps_t), intent(in) :: amps
      type(trc_uccsd_update_t), intent(inout) :: upd
      type(trc_linalg_t), intent(inout) :: la

      real(dp), allocatable :: bt(:, :, :)
      real(dp) :: d_oo, d_vo, size_goo
      integer :: s, o, v, np, i, k, a, p

      call la%sync()
      d_oo = 0.0_dp
      d_vo = 0.0_dp
      size_goo = 0.0_dp
      np = ints%naux
      do s = 1, 2
         o = ints%spin(s)%no
         v = ints%spin(s)%nv
         !$acc update self(upd%dr%spin(s)%btoo, upd%dr%spin(s)%btvo, upd%dr%spin(s)%goo)
         allocate (bt(o + v, o + v, np))
         if (s == 1) call oracle_bt(ints%spin(s)%b_oo, ints%spin(s)%b_ov, ints%spin(s)%b_vv, o, v, np, amps%t1a, bt)
         if (s == 2) call oracle_bt(ints%spin(s)%b_oo, ints%spin(s)%b_ov, ints%spin(s)%b_vv, o, v, np, amps%t1b, bt)
         do p = 1, np
            do k = 1, o
               do i = 1, o
                  d_oo = max(d_oo, abs(upd%dr%spin(s)%btoo(i + o*(k - 1), p) - bt(i, k, p)))
               end do
            end do
            do a = 1, v
               do i = 1, o
                  d_vo = max(d_vo, abs(upd%dr%spin(s)%btvo(i + o*(a - 1), p) - bt(o + a, i, p)))
               end do
            end do
         end do
         size_goo = max(size_goo, maxval(abs(upd%dr%spin(s)%goo)))
         deallocate (bt)
      end do
      ok_dress = d_oo < TOL_HOST .and. d_vo < TOL_HOST .and. size_goo > 1.0e-4_dp
      msg_dress = "nh2: dressed factors vs (1 - T^T) B (1 + T) at the fixed t1, max abs: B~(i,k) "// &
                  to_string(d_oo, "es9.2")//", B~(a,i) "//to_string(d_vo, "es9.2")//" (the t1 part of B~(i,k) is "// &
                  to_string(size_goo, "es9.2")//" at its largest)"
      call say(ok_dress, trim(msg_dress))
   end subroutine dressing_case

   subroutine ladder_case(ints, amps, la)
      !! The three ladders at the fixed amplitudes against host loops over the directly dressed b_vv, at three chunks
      type(trc_uccsd_ints_t), intent(in) :: ints
      type(trc_uccsd_amps_t), intent(in) :: amps
      type(trc_linalg_t), intent(inout) :: la

      type(trc_uccsd_ladder_t) :: lad
      real(dp), allocatable :: bta(:, :, :), btb(:, :, :), za(:, :, :, :), zb(:, :, :, :), zab(:, :, :, :), lp(:)
      real(dp), allocatable :: ha(:, :, :, :), hb(:, :, :, :), hab(:, :, :, :)
      integer :: oa, ob, va, vb, np, k, chunks(3)
      real(dp) :: d_same, d_mixed, d_outside

      oa = ints%spin(UCCSD_ALPHA)%no
      va = ints%spin(UCCSD_ALPHA)%nv
      ob = ints%spin(UCCSD_BETA)%no
      vb = ints%spin(UCCSD_BETA)%nv
      np = ints%naux
      allocate (bta(oa + va, oa + va, np), btb(ob + vb, ob + vb, np))
      call oracle_bt(ints%spin(1)%b_oo, ints%spin(1)%b_ov, ints%spin(1)%b_vv, oa, va, np, amps%t1a, bta)
      call oracle_bt(ints%spin(2)%b_oo, ints%spin(2)%b_ov, ints%spin(2)%b_vv, ob, vb, np, amps%t1b, btb)
      call host_same(oa, va, np, bta(oa + 1:, oa + 1:, :), amps%t2aa, ha)
      call host_same(ob, vb, np, btb(ob + 1:, ob + 1:, :), amps%t2bb, hb)
      call host_mixed(oa, va, ob, vb, np, bta(oa + 1:, oa + 1:, :), btb(ob + 1:, ob + 1:, :), amps%t2ab, hab)
      allocate (za(oa, oa, va, va), zb(ob, ob, vb, vb), zab(oa, ob, va, vb), &
                lp(max(oa*(oa - 1)/2*(va*(va - 1)/2), ob*(ob - 1)/2*(vb*(vb - 1)/2))))
      za = 0.0_dp
      zb = 0.0_dp
      zab = 0.0_dp
      lp = 0.0_dp
      !$acc enter data copyin(za, zb, zab, lp)
      d_same = 0.0_dp
      d_mixed = 0.0_dp
      d_outside = 0.0_dp
      chunks = [0, 1, 5]
      do k = 1, 3
         call lad%init(ints, chunks(k), 0_int64)
         if (lad%status%has_error()) error stop "check_uccsd_run: ladder init: "//lad%status%get_message()
         call zero_device(za, zb, zab)
         call uccsd_ladder_same(lad, ints%spin(UCCSD_ALPHA), amps%t1a, amps%t2aa, lp, za, la)
         call uccsd_ladder_same(lad, ints%spin(UCCSD_BETA), amps%t1b, amps%t2bb, lp, zb, la)
         call uccsd_ladder_mixed(lad, ints, amps%t1a, amps%t1b, amps%t2ab, zab, la)
         call la%sync()
         !$acc update self(za, zb, zab)
         call compare_same(oa, va, za, ha, d_same, d_outside)
         call compare_same(ob, vb, zb, hb, d_same, d_outside)
         d_mixed = max(d_mixed, maxval(abs(zab - hab)))
         call lad%release()
      end do
      !$acc exit data delete(za, zb, zab, lp)
      ok_ladder = d_same < TOL_HOST .and. d_mixed < TOL_HOST .and. d_outside == 0.0_dp .and. maxval(abs(hab)) > 1.0e-3_dp
      msg_ladder = "nh2: ladders vs host loops at chunks 0 (default), 1, 5, max abs: same spin (i<j, a<b) "// &
                   to_string(d_same, "es9.2")//", mixed "//to_string(d_mixed, "es9.2")// &
                   "; same spin elsewhere (must be 0) "//to_string(d_outside, "es9.2")
      call say(ok_ladder, trim(msg_ladder))
   end subroutine ladder_case

   subroutine zero_device(za, zb, zab)
      !! Zeroes the three accumulators, host and device
      real(dp), intent(inout) :: za(:, :, :, :), zb(:, :, :, :), zab(:, :, :, :)
      za = 0.0_dp
      zb = 0.0_dp
      zab = 0.0_dp
      !$acc update device(za, zb, zab)
   end subroutine zero_device

   subroutine host_same(no, nv, np, bvv, t2, h)
      !! h(i,j,a,b) = sum_{c<d} [(ac|bd)~ - (ad|bc)~] t2(i,j,c,d), (ac|bd)~ = sum_P bvv(a,c,P) bvv(b,d,P)
      integer, intent(in) :: no, nv, np
      real(dp), intent(in) :: bvv(nv, nv, np), t2(no, no, nv, nv)
      real(dp), allocatable, intent(out) :: h(:, :, :, :)
      real(dp), allocatable :: v4(:, :, :, :)
      integer :: a, b, c, d
      allocate (v4(nv, nv, nv, nv), h(no, no, nv, nv))
      v4 = reshape(matmul(reshape(bvv, [nv*nv, np]), transpose(reshape(bvv, [nv*nv, np]))), [nv, nv, nv, nv])
      h = 0.0_dp
      do b = 1, nv
         do a = 1, nv
            do d = 1, nv
               do c = 1, d - 1
                  ! v4(a,c,b,d) = (ac|bd)~
                  h(:, :, a, b) = h(:, :, a, b) + (v4(a, c, b, d) - v4(a, d, b, c))*t2(:, :, c, d)
               end do
            end do
         end do
      end do
   end subroutine host_same

   subroutine host_mixed(oa, va, ob, vb, np, bva, bvb, t2ab, h)
      !! h(i,J,a,B) = sum_cD (ac|BD)~ t2ab(i,J,c,D)
      integer, intent(in) :: oa, va, ob, vb, np
      real(dp), intent(in) :: bva(va, va, np), bvb(vb, vb, np), t2ab(oa, ob, va, vb)
      real(dp), allocatable, intent(out) :: h(:, :, :, :)
      real(dp), allocatable :: v4(:, :, :, :)
      integer :: a, b, c, d
      allocate (v4(va, va, vb, vb), h(oa, ob, va, vb))
      v4 = reshape(matmul(reshape(bva, [va*va, np]), transpose(reshape(bvb, [vb*vb, np]))), [va, va, vb, vb])
      h = 0.0_dp
      do b = 1, vb
         do a = 1, va
            do d = 1, vb
               do c = 1, va
                  h(:, :, a, b) = h(:, :, a, b) + v4(a, c, b, d)*t2ab(:, :, c, d)
               end do
            end do
         end do
      end do
   end subroutine host_mixed

   subroutine compare_same(no, nv, z, h, d_in, d_out)
      !! The ladder's accumulator holds h at i < j, a < b and nothing elsewhere
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: z(no, no, nv, nv), h(no, no, nv, nv)
      real(dp), intent(inout) :: d_in, d_out
      integer :: i, j, a, b
      do b = 1, nv
         do a = 1, nv
            do j = 1, no
               do i = 1, no
                  if (i < j .and. a < b) then
                     d_in = max(d_in, abs(z(i, j, a, b) - h(i, j, a, b)))
                  else
                     d_out = max(d_out, abs(z(i, j, a, b)))
                  end if
               end do
            end do
         end do
      end do
   end subroutine compare_same

   subroutine failure_case(ints, la, conv)
      !! The iteration cap, and a NaN in the starting amplitudes, are reported as not converged
      type(trc_uccsd_ints_t), intent(in) :: ints
      type(trc_linalg_t), intent(inout) :: la
      type(trc_uccsd_state_t), intent(in) :: conv

      type(trc_uccsd_state_t) :: st
      type(trc_uccsd_options_t) :: opts
      logical :: ok_cap, ok_nan
      character(len=:), allocatable :: m_cap, m_nan

      opts = tight_options()
      opts%max_iterations = 2
      call trc_uccsd_solve(ints, opts, la, st)
      ok_cap = .not. st%result%converged .and. st%result%finite .and. st%result%iterations == 2 .and. &
               index(st%result%message, "not converged in 2 iterations") > 0 .and. allocated(st%amps%t1a)
      m_cap = trim(st%result%message)
      call st%release()

      opts = tight_options()
      call st%amps%init(ints%spin(1)%no, ints%spin(2)%no, ints%spin(1)%nv, ints%spin(2)%nv)
      st%amps%t2aa = conv%amps%t2aa
      st%amps%t2ab = conv%amps%t2ab
      st%amps%t2bb = conv%amps%t2bb
      st%amps%t2aa(1, 2, 1, 2) = ieee_nan()
      st%use_start = .true.
      call trc_uccsd_solve(ints, opts, la, st)
      ok_nan = .not. st%result%converged .and. .not. st%result%finite .and. st%result%iterations == 0 .and. &
               index(st%result%message, "no finite energy") > 0 .and. st%result%e_ccsd == 0.0_dp
      m_nan = trim(st%result%message)
      call st%release()

      ok_fail = ok_cap .and. ok_nan
      msg_fail = "nh2: cap of 2 iterations: "//m_cap//" | NaN in t2aa(1,2,1,2) of the start: "//m_nan
      call say(ok_fail, trim(msg_fail))
   end subroutine failure_case

   subroutine host_diis_case(ints, la, e_device, it_device)
      !! The device bytes `uccsd_update_bytes` and `uccsd_diis_history_bytes` give are those of the arrays mapped;
      !! the DIIS history on the host, forced and under a cap that refuses the device history, gives the device
      !! history's converged energy (`e_device`, `it_device` iterations, tight options) in as many iterations
      type(trc_uccsd_ints_t), intent(in) :: ints
      type(trc_linalg_t), intent(inout) :: la
      real(dp), intent(in) :: e_device
      integer, intent(in) :: it_device

      type(trc_uccsd_update_t) :: upd
      type(trc_uccsd_diis_t) :: dh
      type(trc_uccsd_state_t) :: st
      type(trc_uccsd_options_t) :: opts
      integer :: oa, va, ob, vb, np, s
      integer(int64) :: mapped, amps_bytes, cap, dev_need, host_need
      logical :: ok_upd, ok_dev, ok_hst, ok_forced, ok_capped
      character(len=:), allocatable :: m_forced, m_capped

      oa = ints%spin(UCCSD_ALPHA)%no
      va = ints%spin(UCCSD_ALPHA)%nv
      ob = ints%spin(UCCSD_BETA)%no
      vb = ints%spin(UCCSD_BETA)%nv
      np = ints%naux
      ! the update at ladder chunk 2: s1..s4, wo1, wo2, every array of the dressing and of the ladder
      call upd%init(ints, 2, 0_int64)
      mapped = size(upd%s1, kind=int64) + size(upd%s2, kind=int64) + size(upd%s3, kind=int64) + &
               size(upd%s4, kind=int64) + size(upd%wo1, kind=int64) + size(upd%wo2, kind=int64) + &
               size(upd%dr%ztot, kind=int64) + size(upd%dr%pa, kind=int64) + size(upd%dr%pb, kind=int64) + &
               size(upd%lad%rowf, kind=int64) + size(upd%lad%colf, kind=int64) + size(upd%lad%cbuf, kind=int64) + &
               size(upd%lad%w2, kind=int64) + size(upd%lad%taus, kind=int64)
      do s = 1, 2
         mapped = mapped + dspin_doubles(upd%dr%spin(s))
      end do
      ok_upd = 8_int64*mapped == uccsd_update_bytes(oa, va, ob, vb, np, upd%lad%nch) .and. upd%lad%nch == 2
      call upd%release()
      ! the history on the device (err, vec, comb, the partials, the weights) and on the host (two columns mapped)
      call dh%init(oa, va, ob, vb, 8)
      mapped = size(dh%err, kind=int64) + size(dh%vec, kind=int64) + size(dh%comb, kind=int64) + &
               size(dh%part, kind=int64) + size(dh%coef, kind=int64)
      ok_dev = 8_int64*mapped == uccsd_diis_history_bytes(oa, va, ob, vb, 8) .and. .not. dh%host
      call dh%init(oa, va, ob, vb, 8, host=.true.)
      mapped = 2_int64*dh%n + size(dh%part, kind=int64) + size(dh%coef, kind=int64)
      ok_hst = 8_int64*mapped == uccsd_diis_history_bytes(oa, va, ob, vb, 8, host=.true.) .and. dh%host .and. &
               size(dh%vec, 2) == 8
      call dh%release()

      ! forced onto the host
      opts = tight_options()
      opts%diis_host = .true.
      call trc_uccsd_solve(ints, opts, la, st)
      ok_forced = st%result%converged .and. st%result%diis_host .and. st%result%iterations == it_device .and. &
                  abs(st%result%e_ccsd - e_device) < TOL_HOST
      m_forced = "forced: diis_host "//merge("T", "F", st%result%diis_host)//", "//to_string(st%result%iterations)// &
                 " iterations, E - E(device history) "//to_string(st%result%e_ccsd - e_device, "es9.2")
      call st%release()
      ! a cap every other part fits and the device history does not (refused before the host history existed):
      ! the driver keeps it on the host
      amps_bytes = 8_int64*(int(oa, int64)*va + int(ob, int64)*vb + int(oa, int64)**2*va**2 + &
                            int(oa, int64)*ob*va*vb + int(ob, int64)**2*vb**2)
      host_need = uccsd_diis_history_bytes(oa, va, ob, vb, 8, host=.true.)
      dev_need = uccsd_diis_history_bytes(oa, va, ob, vb, 8)
      cap = max(amps_bytes, uccsd_update_bytes(oa, va, ob, vb, np, 1), host_need) + 1024_int64
      opts = tight_options()
      opts%ladder_chunk = 1
      opts%device_free_cap = cap
      call trc_uccsd_solve(ints, opts, la, st)
      ok_capped = dev_need > cap .and. .not. st%result%refused .and. st%result%converged .and. st%result%diis_host &
                  .and. st%result%iterations == it_device .and. abs(st%result%e_ccsd - e_device) < TOL_HOST
      m_capped = "cap "//to_string(cap)//" bytes (device history "//to_string(dev_need)//"): refused "// &
                 merge("T", "F", st%result%refused)//", diis_host "//merge("T", "F", st%result%diis_host)//", "// &
                 to_string(st%result%iterations)//" iterations, E - E(device history) "// &
                 to_string(st%result%e_ccsd - e_device, "es9.2")//" "//trim(st%result%message)
      call st%release()
      ok_host = ok_upd .and. ok_dev .and. ok_hst .and. ok_forced .and. ok_capped
      msg_host = "nh2: update bytes = mapped "//merge("T", "F", ok_upd)//"; device history bytes = mapped "// &
                 merge("T", "F", ok_dev)//"; host history bytes = mapped "//merge("T", "F", ok_hst)//" | "// &
                 m_forced//" | "//m_capped
      call say(ok_host, trim(msg_host))
   end subroutine host_diis_case

   function dspin_doubles(d) result(n)
      !! The doubles of every array of one spin's dressing
      type(trc_uccsd_dspin_t), intent(in) :: d
      integer(int64) :: n

      n = size(d%goo, kind=int64) + size(d%btoo, kind=int64) + size(d%btvo, kind=int64) + size(d%gvo, kind=int64) + &
          size(d%x, kind=int64) + size(d%ut, kind=int64) + size(d%bovp, kind=int64) + size(d%z, kind=int64) + &
          size(d%bz_ov, kind=int64) + size(d%fov, kind=int64) + size(d%foo, kind=int64) + size(d%fvv, kind=int64) + &
          size(d%fvo, kind=int64) + size(d%fbar_oo, kind=int64) + size(d%fbar_vv, kind=int64) + &
          size(d%m_oo, kind=int64)
   end function dspin_doubles

   subroutine memory_case(ints, la)
      !! Too little free device memory is a refusal with a message, at the amplitudes and at the update
      type(trc_uccsd_ints_t), intent(in) :: ints
      type(trc_linalg_t), intent(inout) :: la

      type(trc_uccsd_state_t) :: st
      type(trc_uccsd_options_t) :: opts
      integer(int64) :: oa, ob, va, vb, amps_bytes
      logical :: ok_amps, ok_upd, ok_after
      character(len=:), allocatable :: m_amps, m_upd

      oa = ints%spin(1)%no
      va = ints%spin(1)%nv
      ob = ints%spin(2)%no
      vb = ints%spin(2)%nv
      amps_bytes = 8_int64*(oa*va + ob*vb + oa*oa*va*va + oa*ob*va*vb + ob*ob*vb*vb)
      opts = tight_options()
      opts%device_free_cap = 1024_int64
      call trc_uccsd_solve(ints, opts, la, st)
      ok_amps = st%result%refused .and. .not. st%result%converged .and. index(st%result%message, "trc_uccsd_inter") > 0 &
                .and. .not. allocated(st%amps%t1a) .and. st%result%iterations == 0
      m_amps = trim(st%result%message)
      call st%release()
      ! the amplitudes (both sets) fit, the update's four o^2 v^2 buffers do not
      opts%device_free_cap = amps_bytes + 8_int64
      call trc_uccsd_solve(ints, opts, la, st)
      ok_upd = st%result%refused .and. index(st%result%message, "trc_uccsd_update") > 0 .and. &
               .not. allocated(st%amps%t1a) .and. st%result%iterations == 0
      m_upd = trim(st%result%message)
      call st%release()
      ! the cap is lifted again: the same call runs
      opts%device_free_cap = 0_int64
      opts%max_iterations = 1
      call trc_uccsd_solve(ints, opts, la, st)
      ok_after = .not. st%result%refused .and. st%result%iterations == 1
      call st%release()
      ok_memory = ok_amps .and. ok_upd .and. ok_after
      msg_memory = "nh2: cap 1 kB: "//m_amps//" | cap = one amplitude set: "//m_upd//" | uncapped afterwards runs: "// &
                   merge("T", "F", ok_after)
      call say(ok_memory, trim(msg_memory))
   end subroutine memory_case

   subroutine compute_closed_shell()
      !! Water's RHF orbitals given to the unrestricted types as both spins: one update from the MP2 guess and a
      !! nonzero t1 is the restricted update in spin blocks, and the converged energies agree
      type(trc_basis_t) :: bas, aux
      type(trc_pairlist_t) :: pl
      type(trc_scf_result_t) :: res
      type(trc_rccsd_ints_t) :: rints
      type(trc_rccsd_ints_options_t) :: ropts
      type(trc_uccsd_ints_t) :: uints
      type(trc_uccsd_ints_options_t) :: uopts
      type(trc_rccsd_amps_t) :: ramps, rnew
      type(trc_rccsd_update_t) :: rupd
      type(trc_uccsd_amps_t) :: uamps, unew
      type(trc_uccsd_update_t) :: uupd
      type(trc_uccsd_state_t) :: ust
      type(trc_uccsd_options_t) :: uo
      type(trc_rccsd_options_t) :: ro
      type(trc_rccsd_result_t) :: rres
      type(trc_linalg_t) :: la
      integer, allocatable :: zint(:)
      real(dp), allocatable :: cmo2(:, :, :), eps2(:, :), anti(:, :, :, :)
      integer :: nocc, nmo, s, i, a, no, nv
      real(dp) :: e_r, d_t1, d_t2ab, d_t2aa, d_e
      logical :: supported

      call load_molecule(1, bas, aux, pl, zint, nocc, supported)
      if (.not. supported) return
      nmo = bas%nao_sph
      call run_scf(bas, nocc, res)
      ropts%nalpha = nocc
      ropts%nbeta = nocc
      ropts%nfrozen = 1
      call rints%build(bas, aux, pl, res%cmo(:, :, 1), res%eps(:, 1), la, ropts)
      if (rints%status%has_error()) error stop "check_uccsd_run: restricted build: "//rints%status%get_message()
      allocate (cmo2(nmo, nmo, 2), eps2(nmo, 2))
      do s = 1, 2
         cmo2(:, :, s) = res%cmo(:, :, 1)
         eps2(:, s) = res%eps(:, 1)
      end do
      uopts%nalpha = nocc
      uopts%nbeta = nocc
      uopts%nfrozen = 1
      call uints%build(bas, aux, pl, cmo2, eps2, la, uopts)
      if (uints%status%has_error()) error stop "check_uccsd_run: unrestricted build: "//uints%status%get_message()
      no = rints%no
      nv = rints%nv

      call rupd%init(rints)
      if (rupd%status%has_error()) error stop "check_uccsd_run: restricted update: "//rupd%status%get_message()
      call ramps%init(no, nv)
      call rnew%init(no, nv)
      call rccsd_inter_mp2_guess(rints, ramps, rupd%scr, e_r)
      do a = 1, nv
         do i = 1, no
            ramps%t1(i, a) = 0.01_dp*sin(real(i + 2*a, dp))
         end do
      end do
      call ramps%push()
      call uamps%init(no, no, nv, nv)
      call unew%init(no, no, nv, nv)
      call uccsd_inter_mp2_guess(uints, uamps, e_r)
      uamps%t1a = ramps%t1
      uamps%t1b = ramps%t1
      call uamps%push()
      call rupd%step(rints, ramps, rnew, la)
      call uupd%init(uints, 0, 0_int64)
      call uupd%step(uints, uamps, unew, la)
      if (uupd%status%has_error()) error stop "check_uccsd_run: closed-shell step: "//uupd%status%get_message()
      call rnew%pull()
      call unew%pull()
      anti = rnew%t2 - reshape(rnew%t2, shape(rnew%t2), order=[1, 2, 4, 3])
      d_t1 = max(maxval(abs(unew%t1a - rnew%t1)), maxval(abs(unew%t1b - rnew%t1)))
      d_t2ab = maxval(abs(unew%t2ab - rnew%t2))
      d_t2aa = max(maxval(abs(unew%t2aa - anti)), maxval(abs(unew%t2bb - anti)))
      call uupd%release()
      call rupd%release()

      ro%nocc = nocc
      ro%nfrozen = 1
      ro%conv_energy = 1.0e-12_dp
      ro%conv_amplitude = 1.0e-10_dp
      ro%max_iterations = 200
      call trc_rccsd_run(bas, aux, pl, res%cmo(:, :, 1), res%eps(:, 1), rres, ro, la)
      uo = tight_options()
      call trc_uccsd_solve(uints, uo, la, ust)
      d_e = abs(ust%result%e_ccsd - rres%e_ccsd)
      ok_closed = d_t1 < TOL_CLOSED .and. d_t2ab < TOL_CLOSED .and. d_t2aa < TOL_CLOSED .and. d_e < TOL_CLOSED_E .and. &
                  rres%converged .and. ust%result%converged .and. maxval(abs(rnew%t1)) > 1.0e-4_dp .and. &
                  abs(ust%result%t1_diagnostic - rres%t1_diagnostic) < 1.0e-9_dp
      msg_closed = "water: one update, unrestricted minus restricted, max abs: t1a/t1b "//to_string(d_t1, "es9.2")// &
                   ", t2ab "//to_string(d_t2ab, "es9.2")//", t2aa/t2bb vs t2 - t2(ijba) "//to_string(d_t2aa, "es9.2")// &
                   "; converged E_CCSD "//to_string(ust%result%e_ccsd, "f20.14")//" minus restricted "// &
                   to_string(d_e, "es9.2")//" ("//to_string(ust%result%iterations)//" vs "// &
                   to_string(rres%iterations)//" iterations); T1 diagnostics differ by "// &
                   to_string(abs(ust%result%t1_diagnostic - rres%t1_diagnostic), "es9.2")
      call say(ok_closed, trim(msg_closed))
      call ust%release()
      call ramps%release()
      call rnew%release()
      call uamps%release()
      call unew%release()
      call uints%release()
      call rints%release()
      call la%release()
      call pl%release()
      call aux%release()
      call bas%release()
   end subroutine compute_closed_shell

end module check_uccsd_run_suite

program check_uccsd_run
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite
   use check_uccsd_run_suite, only: collect_check_uccsd_run
   implicit none
   integer :: stat
   stat = 0
   call run_testsuite(collect_check_uccsd_run, error_unit, stat, parallel=.false.)
   if (stat > 0) then
      write (error_unit, "(i0, a)") stat, " test(s) failed"
      error stop 1
   end if
end program check_uccsd_run
