module check_uccsd_triples_suite
   !!
   !! The perturbative triples (T) of open-shell RI-CCSD(T): the device routine (src/post_hf/ccsd/trc_uccsd_triples_dev.F90)
   !! and the host reference (trc_uccsd_triples.F90, pyscf's uccsd_t_slow written out) on a UHF reference: NH2, a Cs HO2
   !! and triplet O2, cc-pVDZ with cc-pVDZ-RIFIT, the molecules, UHF and fixed amplitudes of check_uccsd_ints
   !! (uccsd_test_support), whose references (test/pyscf_refs/uccsd_ints_*.ref, generate.py's gen_uccsd_ints) carry
   !! E_T_FIXED: pyscf's uccsd_t.kernel at those amplitudes (t2 the MP2 guess, t1 the dipole recipe `fixed_t1`).
   !!
   !! Cases:
   !!   per molecule  E(T) at the fixed amplitudes, reference and device, against E_T_FIXED
   !!   per molecule  device against reference, each spin case aaa, bbb, aab, abb on its own
   !!   all three     the same at perturbed amplitudes (every block moved, antisymmetry kept, t1 of both spins moved)
   !!   water         RHF orbitals as both spins and the restricted amplitudes mapped (t2ab = t2, t2aa = t2bb =
   !!                 t2 - t2 with i,j exchanged, t1a = t1b = t1): E(T) of both routines equals the restricted (T)
   !!                 of trc_rccsd_triples on the same amplitudes, with aaa = bbb and aab = abb
   !!   nh2           tiles of 1 and 2 triples, a large budget, and slice caches that force blocks of one orbital
   !!                 (and a partial cache) give the per-case energies of the default run, every tile but a case's
   !!                 last one full
   !!   nh2           the device memory check: one byte short of a case's plan is refused with the sizes, the plan's
   !!                 own bytes are not; the cap of one call does not outlive it
   !!   nh2 frozen 3  two alpha and one beta active occupied orbitals: aaa, bbb and abb are exactly zero and launch
   !!                 nothing, aab matches the reference
   !!   refusals      unbuilt integrals, amplitudes of other sizes, a budget below one triple, each by its message
   !!
   !! pyscf never runs here; the reference file is read, not written.
   use pic_types, only: dp, int64
   use pic_strings, only: to_string
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use trc_api, only: trc_basis_t, trc_pairlist_t, trc_bind_device
   use trc_scf_driver, only: trc_scf_result_t
   use trc_error, only: error_t
   use trc_linalg, only: trc_linalg_t
   use trc_rccsd_ints, only: trc_rccsd_ints_t, trc_rccsd_ints_options_t
   use trc_rccsd_inter, only: trc_rccsd_amps_t, trc_rccsd_scratch_t, rccsd_inter_mp2_guess
   use trc_rccsd_triples, only: rccsd_triples_reference
   use trc_uccsd_ints, only: trc_uccsd_ints_t, trc_uccsd_ints_options_t, UCCSD_ALPHA, UCCSD_BETA
   use trc_uccsd_inter, only: trc_uccsd_amps_t, uccsd_inter_mp2_guess
   use trc_uccsd_triples, only: trc_uccsd_triples_options_t, uccsd_triples_run
   use trc_uccsd_triples_dev, only: trc_uccsd_triples_stats_t, UCCSD_T_NCASE, UCCSD_T_CASE_NAME, UCCSD_T_AAA, &
                                    UCCSD_T_BBB, UCCSD_T_AAB, UCCSD_T_ABB
   use rccsd_test_support, only: load_molecule, run_scf, mo_dipoles
   use uccsd_test_support, only: NUMOL, UMOL_LABEL, UMOL_REF, UMOL_NFROZEN, load_open_shell, run_uhf, fixed_t1
   use pyscf_ref_io, only: ref_require, ref_close
   implicit none
   private
   public :: collect_check_uccsd_triples

   ! Tolerances sit about one order above what is measured (GH200, nvfortran 26.5); measured values are in brackets.
   real(dp), parameter :: TOL_PYSCF_FIXED = 1.0e-13_dp
   !! E(T) at fixed amplitudes against pyscf, absolute: check_rccsd_triples' TOL_PYSCF_FIXED [see the run's output]
   real(dp), parameter :: TOL_DEV_HOST = 1.0e-14_dp
   !! device against the host reference, absolute, per spin case: the same numbers summed in another order
   real(dp), parameter :: TOL_PLAN = 1.0e-15_dp
   !! the same device routine with other tiles or slice caches, per spin case, absolute
   real(dp), parameter :: TOL_CLOSED = 1.0e-14_dp
   !! the closed-shell E(T) through the unrestricted routines against the restricted (T), absolute

   integer, parameter :: NTEST = 12
   integer, parameter :: T_FIXED = 1      !! 1..3: E_T_FIXED per molecule
   integer, parameter :: T_CASES = 4      !! 4..6: device vs reference per spin case, per molecule
   integer, parameter :: T_PERTURBED = 7
   integer, parameter :: T_CLOSED = 8
   integer, parameter :: T_PLAN = 9
   integer, parameter :: T_MEMORY = 10
   integer, parameter :: T_ZERO = 11
   integer, parameter :: T_REFUSALS = 12

   logical :: computed = .false.
   logical :: ok_test(NTEST) = .false.
   character(len=800) :: msg_test(NTEST) = "not computed"
   real(dp) :: worst_perturbed = 0.0_dp
   character(len=400) :: why_perturbed = ""

contains

   subroutine collect_check_uccsd_triples(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("nh2: E(T) at fixed amplitudes vs pyscf", test_t1_nh2), &
                  new_unittest("ho2: E(T) at fixed amplitudes vs pyscf", test_t1_ho2), &
                  new_unittest("o2 triplet: E(T) at fixed amplitudes vs pyscf", test_t1_o2), &
                  new_unittest("nh2: device vs reference per spin case", test_t2_nh2), &
                  new_unittest("ho2: device vs reference per spin case", test_t2_ho2), &
                  new_unittest("o2 triplet: device vs reference per spin case", test_t2_o2), &
                  new_unittest("perturbed amplitudes: device vs reference per spin case", test_perturbed), &
                  new_unittest("water closed shell: unrestricted (T) = restricted (T)", test_closed), &
                  new_unittest("nh2: tiles, budget and slice cache change nothing", test_plan), &
                  new_unittest("nh2: device memory check refuses one byte short", test_memory), &
                  new_unittest("nh2 frozen 3: empty spin cases are zero", test_zero), &
                  new_unittest("refusals: each by its message", test_refusals) &
                  ]
   end subroutine collect_check_uccsd_triples

   subroutine test_t1_nh2(error)
      type(error_type), allocatable, intent(out) :: error
      call run_test(error, T_FIXED)
   end subroutine test_t1_nh2

   subroutine test_t1_ho2(error)
      type(error_type), allocatable, intent(out) :: error
      call run_test(error, T_FIXED + 1)
   end subroutine test_t1_ho2

   subroutine test_t1_o2(error)
      type(error_type), allocatable, intent(out) :: error
      call run_test(error, T_FIXED + 2)
   end subroutine test_t1_o2

   subroutine test_t2_nh2(error)
      type(error_type), allocatable, intent(out) :: error
      call run_test(error, T_CASES)
   end subroutine test_t2_nh2

   subroutine test_t2_ho2(error)
      type(error_type), allocatable, intent(out) :: error
      call run_test(error, T_CASES + 1)
   end subroutine test_t2_ho2

   subroutine test_t2_o2(error)
      type(error_type), allocatable, intent(out) :: error
      call run_test(error, T_CASES + 2)
   end subroutine test_t2_o2

   subroutine test_perturbed(error)
      type(error_type), allocatable, intent(out) :: error
      call run_test(error, T_PERTURBED)
   end subroutine test_perturbed

   subroutine test_closed(error)
      type(error_type), allocatable, intent(out) :: error
      call run_test(error, T_CLOSED)
   end subroutine test_closed

   subroutine test_plan(error)
      type(error_type), allocatable, intent(out) :: error
      call run_test(error, T_PLAN)
   end subroutine test_plan

   subroutine test_memory(error)
      type(error_type), allocatable, intent(out) :: error
      call run_test(error, T_MEMORY)
   end subroutine test_memory

   subroutine test_zero(error)
      type(error_type), allocatable, intent(out) :: error
      call run_test(error, T_ZERO)
   end subroutine test_zero

   subroutine test_refusals(error)
      type(error_type), allocatable, intent(out) :: error
      call run_test(error, T_REFUSALS)
   end subroutine test_refusals

   subroutine run_test(error, it)
      type(error_type), allocatable, intent(out) :: error
      integer, intent(in) :: it
      call ensure_computed()
      call check(error, ok_test(it), trim(msg_test(it)))
   end subroutine run_test

   subroutine ensure_computed()
      integer :: im, dev
      if (computed) return
      dev = trc_bind_device(0)
      why_perturbed = ""
      do im = 1, NUMOL
         call compute_molecule(im)
      end do
      ok_test(T_PERTURBED) = worst_perturbed < TOL_DEV_HOST .and. len_trim(why_perturbed) == 0
      msg_test(T_PERTURBED) = "perturbed amplitudes, device vs reference, worst spin case over the three molecules "// &
                              to_string(worst_perturbed, "es9.2")//trim(why_perturbed)
      call say(ok_test(T_PERTURBED), trim(msg_test(T_PERTURBED)))
      call compute_closed_shell()
      computed = .true.
   end subroutine ensure_computed

   subroutine say(passed, text)
      !! Prints a case's outcome so a run shows the measured numbers
      logical, intent(in) :: passed
      character(len=*), intent(in) :: text
      print "(a,l1,a,a)", "  check_uccsd_triples ", passed, " ", text
   end subroutine say

   subroutine record(it, passed, text)
      integer, intent(in) :: it
      logical, intent(in) :: passed
      character(len=*), intent(in) :: text
      ok_test(it) = passed
      msg_test(it) = text
      call say(passed, text)
   end subroutine record

   subroutine run_both(ints, amps, e_ref, p_ref, e_dev, p_dev, why, dev_opts, st)
      !! The reference and the device routine on the same inputs; `why` collects a refusal of either
      type(trc_uccsd_ints_t), intent(in) :: ints
      type(trc_uccsd_amps_t), intent(in) :: amps
      real(dp), intent(out) :: e_ref, p_ref(UCCSD_T_NCASE), e_dev, p_dev(UCCSD_T_NCASE)
      character(len=*), intent(inout) :: why
      type(trc_uccsd_triples_options_t), intent(in), optional :: dev_opts
      type(trc_uccsd_triples_stats_t), intent(out), optional :: st
      type(trc_uccsd_triples_options_t) :: o
      type(error_t) :: status

      o%use_device = .false.
      call uccsd_triples_run(ints, amps, e_ref, status, o, e_case=p_ref)
      if (status%has_error()) why = trim(why)//" [reference: "//status%get_message()//"]"
      o%use_device = .true.
      if (present(dev_opts)) o = dev_opts
      o%use_device = .true.
      call uccsd_triples_run(ints, amps, e_dev, status, o, e_case=p_dev, stats=st)
      if (status%has_error()) why = trim(why)//" [device: "//status%get_message()//"]"
   end subroutine run_both

   function cases_text(p) result(s)
      !! "aaa x bbb x aab x abb x"
      real(dp), intent(in) :: p(UCCSD_T_NCASE)
      character(len=:), allocatable :: s
      integer :: c
      s = ""
      do c = 1, UCCSD_T_NCASE
         s = s//" "//UCCSD_T_CASE_NAME(c)//" "//to_string(p(c), "es9.2")
      end do
   end function cases_text

   subroutine read_e_t_fixed(name, sizes, e_t_fixed)
      !! E_T_FIXED of reference file `name` (the records before it are skipped), and its NOA NOB NVA NVB
      character(len=*), intent(in) :: name
      integer, intent(out) :: sizes(4)
      real(dp), intent(out) :: e_t_fixed
      character(len=512) :: line
      integer :: u, ios, n
      character(len=16) :: tag

      call ref_require(name, u)
      e_t_fixed = huge(1.0_dp)
      sizes = -1
      n = 0
      do
         read (u, "(a)", iostat=ios) line
         if (ios /= 0) exit
         if (len_trim(line) == 0) cycle
         if (line(1:1) == "#") cycle
         read (line, *, iostat=ios) tag
         if (ios /= 0) cycle
         select case (trim(tag))
         case ("NOA"); read (line, *) tag, sizes(1)
         case ("NOB"); read (line, *) tag, sizes(2)
         case ("NVA"); read (line, *) tag, sizes(3)
         case ("NVB"); read (line, *) tag, sizes(4)
         case ("E_T_FIXED")
            read (line, *) tag, e_t_fixed
            exit
         end select
      end do
      call ref_close(u)
   end subroutine read_e_t_fixed

   subroutine perturb(amps)
      !! Moves every amplitude by a smooth deterministic pattern, keeping t2aa and t2bb antisymmetric in (i,j) and in
      !! (a,b); host and device copies equal afterwards
      type(trc_uccsd_amps_t), intent(inout) :: amps
      integer :: i, j, a, b

      do a = 1, amps%nva
         do i = 1, amps%noa
            amps%t1a(i, a) = amps%t1a(i, a) + 0.004_dp*cos(real(i, dp) + 0.3_dp*a)
         end do
      end do
      do a = 1, amps%nvb
         do i = 1, amps%nob
            amps%t1b(i, a) = amps%t1b(i, a) - 0.003_dp*sin(0.7_dp*i + 0.2_dp*a)
         end do
      end do
      do b = 1, amps%nvb
         do a = 1, amps%nva
            do j = 1, amps%nob
               do i = 1, amps%noa
                  amps%t2ab(i, j, a, b) = amps%t2ab(i, j, a, b) + 0.002_dp*sin(1.3_dp*i + 0.7_dp*j + 0.31_dp*a + 0.17_dp*b)
               end do
            end do
         end do
      end do
      call antisym_move(amps%noa, amps%nva, amps%t2aa, 0.9_dp)
      call antisym_move(amps%nob, amps%nvb, amps%t2bb, 1.4_dp)
      call amps%push()
   end subroutine perturb

   subroutine antisym_move(no, nv, t2, f)
      !! t2 += x - x(j,i) - x(b,a) + x(j,i,b,a) with x(i,j,a,b) = 0.002 sin(f i + 1.7 j + 0.23 a + 0.41 b)
      integer, intent(in) :: no, nv
      real(dp), intent(inout) :: t2(no, no, nv, nv)
      real(dp), intent(in) :: f
      integer :: i, j, a, b

      do b = 1, nv
         do a = 1, nv
            do j = 1, no
               do i = 1, no
                  t2(i, j, a, b) = t2(i, j, a, b) + x(i, j, a, b) - x(j, i, a, b) - x(i, j, b, a) + x(j, i, b, a)
               end do
            end do
         end do
      end do

   contains

      pure function x(p, q, r, s) result(v)
         integer, intent(in) :: p, q, r, s
         real(dp) :: v
         v = 0.002_dp*sin(f*p + 1.7_dp*q + 0.23_dp*r + 0.41_dp*s)
      end function x

   end subroutine antisym_move

   subroutine compute_molecule(im)
      !! UHF, the blocks, the fixed amplitudes, and every number the cases of radical `im` compare
      integer, intent(in) :: im

      type(trc_basis_t) :: bas, aux
      type(trc_pairlist_t) :: pl
      type(trc_scf_result_t) :: res
      type(trc_uccsd_ints_t) :: ints
      type(trc_uccsd_amps_t) :: amps
      type(trc_linalg_t) :: la
      type(trc_uccsd_triples_stats_t) :: st
      real(dp), allocatable :: cstack(:, :), dip(:, :, :)
      integer :: nalpha, nbeta, nfz, nmo, noa, nob, nva, nvb, nacta, sizes(4)
      real(dp) :: e_ref, e_dev, p_ref(UCCSD_T_NCASE), p_dev(UCCSD_T_NCASE), e_pyscf, d_ref, d_dev, d_cases, e_mp2
      character(len=:), allocatable :: label
      character(len=400) :: why
      logical :: supported, ok

      label = trim(UMOL_LABEL(im))//": "
      nfz = UMOL_NFROZEN(im)
      call load_open_shell(im, bas, aux, pl, nalpha, nbeta, supported)
      if (.not. supported) then
         print "(a)", "SKIP check_uccsd_triples: this build's density-fitting kernels stop below the cc-pVDZ-RIFIT shells"
         stop 0
      end if
      nmo = bas%nao_sph
      call run_uhf(bas, nalpha, nbeta, res)
      call build(ints, nfz)
      noa = ints%spin(UCCSD_ALPHA)%no
      nva = ints%spin(UCCSD_ALPHA)%nv
      nob = ints%spin(UCCSD_BETA)%no
      nvb = ints%spin(UCCSD_BETA)%nv
      nacta = noa + nva

      ! the fixed amplitudes of check_uccsd_ints: t2 the MP2 guess, t1 from the stacked dipole matrices
      allocate (cstack(nmo, nacta + nob + nvb), dip(nacta + nob + nvb, nacta + nob + nvb, 4))
      cstack(:, 1:nacta) = res%cmo(:, nfz + 1:nmo, 1)
      cstack(:, nacta + 1:) = res%cmo(:, nfz + 1:nmo, 2)
      call mo_dipoles(bas, pl, cstack, dip)
      call amps%init(noa, nob, nva, nvb)
      if (amps%status%has_error()) error stop "check_uccsd_triples: amps%init: "//amps%status%get_message()
      call uccsd_inter_mp2_guess(ints, amps, e_mp2)
      if (amps%status%has_error()) error stop "check_uccsd_triples: mp2 guess: "//amps%status%get_message()
      call fixed_t1(dip, 0, noa, ints%spin(UCCSD_ALPHA)%eps_o, ints%spin(UCCSD_ALPHA)%eps_v, amps%t1a)
      call fixed_t1(dip, nacta, nacta + nob, ints%spin(UCCSD_BETA)%eps_o, ints%spin(UCCSD_BETA)%eps_v, amps%t1b)
      call amps%push()

      why = ""
      call run_both(ints, amps, e_ref, p_ref, e_dev, p_dev, why, st=st)
      call read_e_t_fixed(trim(UMOL_REF(im)), sizes, e_pyscf)
      d_ref = abs(e_ref - e_pyscf)
      d_dev = abs(e_dev - e_pyscf)
      ok = len_trim(why) == 0 .and. d_ref < TOL_PYSCF_FIXED .and. d_dev < TOL_PYSCF_FIXED .and. &
           all(sizes == [noa, nob, nva, nvb])
      call record(T_FIXED + im - 1, ok, label//"E(T) "//to_string(e_dev, "es22.14")//" vs pyscf E_T_FIXED: reference "// &
                  to_string(d_ref, "es9.2")//", device "//to_string(d_dev, "es9.2")//trim(why))
      d_cases = maxval(abs(p_dev - p_ref))
      ok = len_trim(why) == 0 .and. d_cases < TOL_DEV_HOST .and. all(st%ntriples > 0)
      call record(T_CASES + im - 1, ok, label//"device vs reference per case, worst "//to_string(d_cases, "es9.2")// &
                  "; cases"//cases_text(p_ref)//"; device seconds "//to_string(sum(st%seconds), "f8.4")//" (slices "// &
                  to_string(sum(st%seconds_slices), "f8.4")//", gemms "//to_string(sum(st%seconds_gemm), "f8.4")// &
                  ", energy "//to_string(sum(st%seconds_energy), "f8.4")//", packs "// &
                  to_string(sum(st%seconds_pack), "f8.4")//")"//trim(why))

      if (im == 1) then
         call plan_case()
         call memory_case()
         call refusal_case()
      end if

      ! perturbed amplitudes, every block moved
      call perturb(amps)
      why = ""
      call run_both(ints, amps, e_ref, p_ref, e_dev, p_dev, why)
      d_cases = maxval(abs(p_dev - p_ref))
      worst_perturbed = max(worst_perturbed, d_cases)
      if (len_trim(why) > 0) why_perturbed = trim(why_perturbed)//" "//label//trim(why)
      call say(d_cases < TOL_DEV_HOST, label//"perturbed: device vs reference "//to_string(d_cases, "es9.2")// &
               "; cases"//cases_text(p_ref)//"; |E(T) moved| "//to_string(abs(e_ref - e_pyscf), "es9.2"))
      if (abs(e_ref - e_pyscf) < 1.0e-6_dp) why_perturbed = trim(why_perturbed)//" "//label//"perturbation moved nothing"

      if (im == 1) call zero_case()
      call amps%release()
      call ints%release()
      call la%release()
      call pl%release()
      call aux%release()
      call bas%release()

   contains

      subroutine build(target, nfrozen)
         type(trc_uccsd_ints_t), intent(inout) :: target
         integer, intent(in) :: nfrozen
         type(trc_uccsd_ints_options_t) :: bopts
         bopts%nalpha = nalpha
         bopts%nbeta = nbeta
         bopts%nfrozen = nfrozen
         call target%build(bas, aux, pl, res%cmo, res%eps, la, bopts)
         if (target%status%has_error()) error stop "check_uccsd_triples: build: "//target%status%get_message()
      end subroutine build

      subroutine plan_case()
         !! Per-case energies of other plans against the default device run (p_dev): forced tiles of 1 and 2 triples,
         !! a budget far above the need, a slice cache of 200 kB (blocks of one orbital in every case) and of 600 kB
         !! (all of aaa, partly blocked mixed cases)
         type(trc_uccsd_triples_options_t) :: o
         type(trc_uccsd_triples_stats_t) :: sp
         real(dp) :: e, p(UCCSD_T_NCASE), worst
         character(len=400) :: w
         character(len=:), allocatable :: blocks
         integer :: k

         worst = 0.0_dp
         w = ""
         blocks = ""
         do k = 1, 5
            o = trc_uccsd_triples_options_t()
            select case (k)
            case (1); o%device%tile_triples = 1
            case (2); o%device%tile_triples = 2; o%device%slice_bytes = 200000_int64
            case (3); o%device%budget_bytes = 8_int64*1024*1024*1024
            case (4); o%device%slice_bytes = 200000_int64
            case default; o%device%slice_bytes = 600000_int64; o%device%tile_triples = 3
            end select
            call run_dev(o, e, p, w, sp)
            worst = max(worst, maxval(abs(p - p_dev)))
            ! tiles are filled across runs and blocks: every tile but the last of a case is full
            if (any(sp%ntriples > 0 .and. sp%ntiles /= (sp%ntriples + max(sp%ncap, 1_int64) - 1)/max(sp%ncap, 1_int64))) &
               w = trim(w)//" [plan "//to_string(k)//": a tile left part-full before the last]"
            if (k == 4) blocks = " (200 kB: blocks "//to_string(sp%nblock(UCCSD_T_AAA))//" "// &
                                 to_string(sp%nblock(UCCSD_T_BBB))//" "//to_string(sp%nblock(UCCSD_T_AAB))//" "// &
                                 to_string(sp%nblock(UCCSD_T_ABB))//", "//to_string(sum(sp%nslices))//" slices built against "// &
                                 to_string(sum(st%nslices))//" all cached)"
            if (k == 4 .and. .not. (sp%nblock(UCCSD_T_AAA) < noa .and. sp%nblock(UCCSD_T_AAB) < noa .and. &
                                    sum(sp%nslices) > sum(st%nslices))) w = trim(w)//" [200 kB did not block]"
         end do
         call record(T_PLAN, worst < TOL_PLAN .and. len_trim(w) == 0, label//"tiles 1, 2, 3, a large budget, caches of "// &
                     "200 and 600 kB vs the default, worst "//to_string(worst, "es9.2")//blocks//trim(w))
      end subroutine plan_case

      subroutine memory_case()
         !! With a fixed plan (slices and tile set), a cap one byte below the largest case's bytes is refused naming
         !! the sizes; the cap at those bytes is not; the next call without a cap is not
         type(trc_uccsd_triples_options_t) :: o
         type(trc_uccsd_triples_stats_t) :: sp
         type(error_t) :: status
         real(dp) :: e, p(UCCSD_T_NCASE)
         character(len=400) :: w
         integer(int64) :: need, formula(UCCSD_T_NCASE)

         w = ""
         ! every slice cached (NH2 is small): each case's bytes are the header's formula with S = o, Sp = o, Ss = o
         o = trc_uccsd_triples_options_t()
         o%device%tile_triples = 2
         call run_dev(o, e, p, w, sp)
         formula = [same_bytes(noa, nva, sp%ncap(UCCSD_T_AAA)), same_bytes(nob, nvb, sp%ncap(UCCSD_T_BBB)), &
                    mixed_bytes(noa, nva, nob, nvb, sp%ncap(UCCSD_T_AAB)), mixed_bytes(nob, nvb, noa, nva, sp%ncap(UCCSD_T_ABB))]
         if (any(sp%bytes /= formula) .or. any(sp%nslot /= [noa, nob, noa + nob, nob + noa])) &
            w = trim(w)//" [bytes "//to_string(sp%bytes(1))//" "//to_string(sp%bytes(2))//" "//to_string(sp%bytes(3))// &
                " "//to_string(sp%bytes(4))//" vs the header's "//to_string(formula(1))//" "//to_string(formula(2))//" "// &
                to_string(formula(3))//" "//to_string(formula(4))//"]"
         o%device%slice_bytes = 600000_int64
         call run_dev(o, e, p, w, sp)
         need = maxval(sp%bytes)
         o%device_free_cap = need - 1
         call uccsd_triples_run(ints, amps, e, status, o)
         if (.not. status%has_error()) then
            w = trim(w)//" [one byte short not refused]"
         else if (index(status%get_message(), "GB of device memory") == 0 .or. &
                  index(status%get_message(), "scratch") == 0) then
            w = trim(w)//" [refused for another reason: "//status%get_message()//"]"
         end if
         if (e /= 0.0_dp) w = trim(w)//" [a refusal left a nonzero E(T)]"
         o%device_free_cap = need
         call uccsd_triples_run(ints, amps, e, status, o)
         if (status%has_error()) w = trim(w)//" [the plan's own bytes refused: "//status%get_message()//"]"
         o%device_free_cap = 0_int64
         o%device%slice_bytes = 0_int64
         o%device%tile_triples = 0_int64
         call uccsd_triples_run(ints, amps, e, status, o)
         if (status%has_error()) w = trim(w)//" [a call after a capped one refused: "//status%get_message()//"]"
         call record(T_MEMORY, len_trim(w) == 0, label//"bytes of each case = the header formula; cap of "// &
                     to_string(need - 1)//" bytes refused, "//to_string(need)//" not, the next call uncapped"//trim(w))
      end subroutine memory_case

      pure function same_bytes(no, nv, t) result(b)
         !! The header's same-spin DEVICE MEMORY with every slice cached
         integer, intent(in) :: no, nv
         integer(int64), intent(in) :: t
         integer(int64) :: b, o8, v8
         o8 = no
         v8 = nv
         b = 8*(o8*(o8 - 1)/2*v8*(v8 + o8) + o8*v8*v8*(v8 + o8) + 2*v8*v8*(v8 + o8) + 2*(v8 + o8)*v8*min(t, o8 - 2) + &
                v8*ints%naux + t*(v8**3 + 4*v8*v8 + 4*v8 + 1)) + 12*t
      end function same_bytes

      pure function mixed_bytes(nop, nvp, nos, nvs, t) result(b)
         !! The header's mixed DEVICE MEMORY with every slice cached (Sp = nop, Ss = nos)
         integer, intent(in) :: nop, nvp, nos, nvs
         integer(int64), intent(in) :: t
         integer(int64) :: b, op, vp, os, vs
         op = nop
         vp = nvp
         os = nos
         vs = nvs
         b = 8*((vp + op)*vs*op*os + vp*(vs + os)*op*os + op*(op - 1)/2*vp*(vp + op) + &
                op*(vp*vp*(vp + op) + vp*vs*(vs + os)) + os*(vp + op)*vp*vs + vp*vp*vs + max(vp, vs)*ints%naux + &
                2*(vp*vp*(vp + op) + vp*vs*(vs + os)) + 2*min(t, os)*((vp + op)*vs + (vs + os)*vp) + &
                t*(2*vp*vp*vs + vp*vp + 3*vp*vs + 2*vp + 2*vs + 1)) + 12*t
      end function mixed_bytes

      subroutine refusal_case()
         !! Unbuilt integrals, amplitudes of another size, a budget below one triple: refused by both routines (the
         !! budget by the device one), E(T) = 0
         type(trc_uccsd_ints_t) :: empty
         type(trc_uccsd_amps_t) :: wrong
         type(trc_uccsd_triples_options_t) :: o
         character(len=600) :: w

         w = ""
         call expect_refusal(empty, amps, .false., "integral blocks are empty", w)
         call expect_refusal(empty, amps, .true., "integral blocks are empty", w)
         call wrong%init(noa, nob, nva + 1, nvb)
         call expect_refusal(ints, wrong, .false., "differ in their orbital counts", w)
         call expect_refusal(ints, wrong, .true., "differ in their orbital counts", w)
         call wrong%release()
         o = trc_uccsd_triples_options_t()
         o%use_device = .true.
         o%device%budget_bytes = 8_int64
         call expect_refusal(ints, amps, .true., "does not hold one occupied triple", w, o)
         call record(T_REFUSALS, len_trim(w) == 0, "unbuilt integrals, mis-sized amplitudes (both routines), a budget "// &
                     "below one triple: each refused by its message"//trim(w))
      end subroutine refusal_case

      subroutine zero_case()
         !! Freeze 3 per spin: alpha keeps two active occupied orbitals, beta one. aaa, bbb and abb have no triples:
         !! exactly zero in both routines, and the device routine maps and computes nothing for them
         type(trc_uccsd_ints_t) :: few
         type(trc_uccsd_amps_t) :: fa
         type(trc_uccsd_triples_stats_t) :: sz
         real(dp) :: er, ed, pr(UCCSD_T_NCASE), pd(UCCSD_T_NCASE)
         character(len=400) :: w
         logical :: zero

         call build(few, 3)
         call fa%init(few%spin(UCCSD_ALPHA)%no, few%spin(UCCSD_BETA)%no, few%spin(UCCSD_ALPHA)%nv, &
                      few%spin(UCCSD_BETA)%nv)
         call uccsd_inter_mp2_guess(few, fa, e_mp2)
         fa%t1a = 0.01_dp
         fa%t1b = -0.02_dp
         call fa%push()
         w = ""
         call run_both(few, fa, er, pr, ed, pd, w, st=sz)
         zero = pr(UCCSD_T_AAA) == 0.0_dp .and. pr(UCCSD_T_BBB) == 0.0_dp .and. pr(UCCSD_T_ABB) == 0.0_dp .and. &
                pd(UCCSD_T_AAA) == 0.0_dp .and. pd(UCCSD_T_BBB) == 0.0_dp .and. pd(UCCSD_T_ABB) == 0.0_dp .and. &
                sz%bytes(UCCSD_T_AAA) == 0 .and. sz%bytes(UCCSD_T_BBB) == 0 .and. sz%bytes(UCCSD_T_ABB) == 0 .and. &
                sz%ntriples(UCCSD_T_AAA) == 0 .and. sz%ntriples(UCCSD_T_ABB) == 0 .and. sz%ntriples(UCCSD_T_AAB) == 1
         call record(T_ZERO, len_trim(w) == 0 .and. zero .and. abs(pd(UCCSD_T_AAB) - pr(UCCSD_T_AAB)) < TOL_DEV_HOST .and. &
                     abs(pr(UCCSD_T_AAB)) > 1.0e-8_dp .and. few%spin(UCCSD_ALPHA)%no == 2 .and. &
                     few%spin(UCCSD_BETA)%no == 1, label//"frozen 3 (o 2 and 1): aaa, bbb, abb zero and unlaunched: "// &
                     trim(merge("yes", "NO ", zero))//"; aab device vs reference "// &
                     to_string(abs(pd(UCCSD_T_AAB) - pr(UCCSD_T_AAB)), "es9.2")//" (aab "// &
                     to_string(pr(UCCSD_T_AAB), "es10.3")//")"//trim(w))
         call fa%release()
         call few%release()
      end subroutine zero_case

      subroutine run_dev(o, e, p, w, sp)
         type(trc_uccsd_triples_options_t), intent(inout) :: o
         real(dp), intent(out) :: e, p(UCCSD_T_NCASE)
         character(len=*), intent(inout) :: w
         type(trc_uccsd_triples_stats_t), intent(out) :: sp
         type(error_t) :: status
         o%use_device = .true.
         call uccsd_triples_run(ints, amps, e, status, o, e_case=p, stats=sp)
         if (status%has_error()) w = trim(w)//" ["//status%get_message()//"]"
      end subroutine run_dev

   end subroutine compute_molecule

   subroutine expect_refusal(ints, amps, device, keyword, why, opts)
      !! Appends to `why` unless the run is refused with `keyword` in its message and E(T) = 0
      type(trc_uccsd_ints_t), intent(in) :: ints
      type(trc_uccsd_amps_t), intent(in) :: amps
      logical, intent(in) :: device
      character(len=*), intent(in) :: keyword
      character(len=*), intent(inout) :: why
      type(trc_uccsd_triples_options_t), intent(in), optional :: opts
      type(trc_uccsd_triples_options_t) :: o
      type(error_t) :: status
      real(dp) :: e
      character(len=:), allocatable :: who

      if (present(opts)) o = opts
      o%use_device = device
      who = trim(merge("device   ", "reference", device))
      call uccsd_triples_run(ints, amps, e, status, o)
      if (.not. status%has_error()) then
         why = trim(why)//" ["//who//": '"//keyword//"' not refused]"
      else if (index(status%get_message(), keyword) == 0) then
         why = trim(why)//" ["//who//": '"//keyword//"' refused as: "//status%get_message()//"]"
      else if (e /= 0.0_dp) then
         why = trim(why)//" ["//who//": a refusal left E(T) nonzero]"
      end if
   end subroutine expect_refusal

   subroutine compute_closed_shell()
      !! Water's RHF orbitals as both spins and the restricted amplitudes mapped: the unrestricted (T) of both routines
      !! against the restricted host reference on the same amplitudes (t2 the MP2 guess, t1(i,a) = 0.01 sin(i + 2a))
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
      type(error_t) :: status
      integer, allocatable :: zint(:)
      real(dp), allocatable :: cmo2(:, :, :), eps2(:, :)
      integer :: nocc, nmo, s, i, j, a, b, no, nv
      real(dp) :: e_r, e_ref, e_dev, p_ref(UCCSD_T_NCASE), p_dev(UCCSD_T_NCASE), e_mp2, d, d_sym
      character(len=400) :: why
      logical :: supported

      call load_molecule(1, bas, aux, pl, zint, nocc, supported)
      if (.not. supported) return
      nmo = bas%nao_sph
      call run_scf(bas, nocc, res)
      ropts%nalpha = nocc
      ropts%nbeta = nocc
      ropts%nfrozen = 1
      call rints%build(bas, aux, pl, res%cmo(:, :, 1), res%eps(:, 1), la, ropts)
      if (rints%status%has_error()) error stop "check_uccsd_triples: restricted build: "//rints%status%get_message()
      allocate (cmo2(nmo, nmo, 2), eps2(nmo, 2))
      do s = 1, 2
         cmo2(:, :, s) = res%cmo(:, :, 1)
         eps2(:, s) = res%eps(:, 1)
      end do
      uopts%nalpha = nocc
      uopts%nbeta = nocc
      uopts%nfrozen = 1
      call uints%build(bas, aux, pl, cmo2, eps2, la, uopts)
      if (uints%status%has_error()) error stop "check_uccsd_triples: unrestricted build: "//uints%status%get_message()
      no = rints%no
      nv = rints%nv

      call ramps%init(no, nv)
      call scr%init(rints)
      call rccsd_inter_mp2_guess(rints, ramps, scr, e_mp2)
      do a = 1, nv
         do i = 1, no
            ramps%t1(i, a) = 0.01_dp*sin(real(i + 2*a, dp))
         end do
      end do
      call ramps%push()
      call rccsd_triples_reference(rints, ramps, e_r, status)
      why = ""
      if (status%has_error()) why = " [restricted: "//status%get_message()//"]"

      call uamps%init(no, no, nv, nv)
      uamps%t1a = ramps%t1
      uamps%t1b = ramps%t1
      uamps%t2ab = ramps%t2
      do b = 1, nv
         do a = 1, nv
            do j = 1, no
               do i = 1, no
                  uamps%t2aa(i, j, a, b) = ramps%t2(i, j, a, b) - ramps%t2(j, i, a, b)
               end do
            end do
         end do
      end do
      uamps%t2bb = uamps%t2aa
      call uamps%push()
      call run_both(uints, uamps, e_ref, p_ref, e_dev, p_dev, why)
      d = max(abs(e_ref - e_r), abs(e_dev - e_r))
      d_sym = max(abs(p_dev(UCCSD_T_AAA) - p_dev(UCCSD_T_BBB)), abs(p_dev(UCCSD_T_AAB) - p_dev(UCCSD_T_ABB)))
      call record(T_CLOSED, len_trim(why) == 0 .and. d < TOL_CLOSED .and. d_sym < TOL_CLOSED .and. abs(e_r) > 1.0e-5_dp, &
                  "water, RHF orbitals as both spins: restricted (T) "//to_string(e_r, "es20.12")// &
                  ", unrestricted reference and device vs it, worst "//to_string(d, "es9.2")// &
                  "; aaa - bbb, aab - abb (device) "//to_string(d_sym, "es9.2")//"; cases"//cases_text(p_dev)//trim(why))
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

end module check_uccsd_triples_suite

program check_uccsd_triples
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite
   use check_uccsd_triples_suite, only: collect_check_uccsd_triples
   implicit none
   integer :: stat
   stat = 0
   call run_testsuite(collect_check_uccsd_triples, error_unit, stat, parallel=.false.)
   if (stat > 0) then
      write (error_unit, "(i0, a)") stat, " test(s) failed"
      error stop 1
   end if
end program check_uccsd_triples
