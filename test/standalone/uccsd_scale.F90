module uccsd_scale_support
   !! The helpers of the uccsd_scale program (a program keeps no `contains`, see its header)
   use pic_types, only: dp, int64
   use pic_logger, only: global_logger
   use trc_uccsd_ints, only: trc_uccsd_ints_t
   use trc_rccsd_ints, only: trc_rccsd_ints_t
   use trc_device_memory, only: device_memory_free_bytes
   implicit none
   private
   public :: mark, uints_bytes, rints_bytes, gb, ncore_of

contains

   subroutine mark(what)
      !! A phase marker with the time of day in seconds (to match a sampler of the device memory by its clock) and the
      !! free device memory
      character(len=*), intent(in) :: what
      integer :: v(8)
      character(len=160) :: line

      call date_and_time(values=v)
      write (line, "(a,f12.3,a,f9.3,2a)") "MARK ", real(v(5)*3600 + v(6)*60 + v(7), dp) + 1.0e-3_dp*real(v(8), dp), &
         " free_GB ", real(device_memory_free_bytes(), dp)/1.0e9_dp, " ", what
      call global_logger%info(trim(line))
   end subroutine mark

   function gb(bytes) result(x)
      !! bytes in GB (1e9)
      integer(int64), intent(in) :: bytes
      real(dp) :: x

      x = real(bytes, dp)/1.0e9_dp
   end function gb

   function uints_bytes(ints) result(n)
      !! Device bytes of every array the unrestricted integrals hold
      type(trc_uccsd_ints_t), intent(in) :: ints
      integer(int64) :: n
      integer :: s

      n = 0
      do s = 1, 2
         associate (sp => ints%spin(s))
            if (allocated(sp%oooo)) n = n + size(sp%oooo, kind=int64)
            if (allocated(sp%ooov)) n = n + size(sp%ooov, kind=int64)
            if (allocated(sp%oovv)) n = n + size(sp%oovv, kind=int64)
            if (allocated(sp%ovov)) n = n + size(sp%ovov, kind=int64)
            if (allocated(sp%b_oo)) n = n + size(sp%b_oo, kind=int64)
            if (allocated(sp%b_ov)) n = n + size(sp%b_ov, kind=int64)
            if (allocated(sp%b_vv)) n = n + size(sp%b_vv, kind=int64)
         end associate
      end do
      if (allocated(ints%oooo_ab)) n = n + size(ints%oooo_ab, kind=int64)
      if (allocated(ints%ooov_ab)) n = n + size(ints%ooov_ab, kind=int64)
      if (allocated(ints%ooov_ba)) n = n + size(ints%ooov_ba, kind=int64)
      if (allocated(ints%oovv_ab)) n = n + size(ints%oovv_ab, kind=int64)
      if (allocated(ints%oovv_ba)) n = n + size(ints%oovv_ba, kind=int64)
      if (allocated(ints%ovov_ab)) n = n + size(ints%ovov_ab, kind=int64)
      n = 8_int64*n
   end function uints_bytes

   function rints_bytes(ints) result(n)
      !! Device bytes of every array the restricted integrals hold
      type(trc_rccsd_ints_t), intent(in) :: ints
      integer(int64) :: n

      n = 0
      if (allocated(ints%oooo)) n = n + size(ints%oooo, kind=int64)
      if (allocated(ints%ooov)) n = n + size(ints%ooov, kind=int64)
      if (allocated(ints%oovv)) n = n + size(ints%oovv, kind=int64)
      if (allocated(ints%ovov)) n = n + size(ints%ovov, kind=int64)
      if (allocated(ints%b_oo)) n = n + size(ints%b_oo, kind=int64)
      if (allocated(ints%b_ov)) n = n + size(ints%b_ov, kind=int64)
      if (allocated(ints%b_vv)) n = n + size(ints%b_vv, kind=int64)
      n = 8_int64*n
   end function rints_bytes

   pure function ncore_of(z) result(n)
      !! Frozen-core orbitals of the atoms: 1s for Li-Ne, 1s2s2p for Na-Ar
      integer, intent(in) :: z(:)
      integer :: n
      integer :: i

      n = 0
      do i = 1, size(z)
         if (z(i) > 10) then
            n = n + 5
         else if (z(i) > 2) then
            n = n + 1
         end if
      end do
   end function ncore_of

end module uccsd_scale_support

program uccsd_scale
   !! Scale and memory of the open-shell RI-CCSD(T) (trc_uccsd_*), against the restricted one on a closed shell.
   !! Not a test: a measuring tool.
   !!
   !!   uccsd_scale <xyz> <basis.json> <aux.json> <charge> <unpaired> [mode] [nfrozen] [flags]
   !!
   !! mode: "both" (default; a closed shell only: the restricted run, then the unrestricted one on the same RHF
   !! orbitals for both spins, and the energies compared), "u" (the unrestricted run alone; an open shell runs UHF),
   !! "r" (the restricted run alone). nfrozen: frozen orbitals per spin, -1 or absent for the cores of the atoms.
   !! flags, any of: "host" (the unrestricted DIIS history on the host), "noT" (no (T)), "all" (the unrestricted
   !! integrals with every block, `all_blocks`).
   !!
   !! Prints the dimensions, E_MP2, E_CCSD, E(T), the iterations, the solvers' step tables (verbose), the (T) time by
   !! part, and the device bytes the memory formulas of the headers predict. Lines "MARK <seconds of the day> <phase>"
   !! bound the phases, so that a sampler of the process's device memory (nvidia-smi --query-compute-apps) can be cut
   !! into the peak of each phase.
   use pic_types, only: dp, int64
   use pic_logger, only: global_logger
   use pic_strings, only: to_string
   use trc_api, only: trc_basis_t, trc_pairlist_t, trc_bind_device
   use trc_basis_json, only: trc_basis_from_json
   use trc_error, only: error_t
   use trc_test_basis, only: read_xyz
   use trc_scf_driver, only: trc_scf_options_t, trc_scf_result_t, trc_scf_run
   use trc_linalg, only: trc_linalg_t
   use trc_rccsd_driver, only: trc_rccsd_options_t, trc_rccsd_state_t, trc_rccsd_solve
   use trc_rccsd_triples, only: trc_rccsd_triples_options_t, rccsd_triples_finish
   use trc_uccsd_ints, only: trc_uccsd_ints_t, trc_uccsd_ints_options_t, UCCSD_ALPHA, UCCSD_BETA
   use trc_uccsd_driver, only: trc_uccsd_options_t, trc_uccsd_state_t, trc_uccsd_solve
   use trc_uccsd_update, only: uccsd_update_bytes
   use trc_uccsd_diis, only: uccsd_diis_history_bytes
   use trc_uccsd_triples, only: trc_uccsd_triples_options_t, uccsd_triples_run
   use trc_uccsd_triples_dev, only: trc_uccsd_triples_stats_t, UCCSD_T_NCASE, UCCSD_T_CASE_NAME
   use uccsd_scale_support, only: mark, uints_bytes, rints_bytes, gb, ncore_of
   implicit none

   real(dp), parameter :: CONV_E = 1.0e-10_dp
   !! both solvers converge to these, tighter than their defaults, so that the energies compare to 1e-9 whatever
   !! iteration each stops at
   real(dp), parameter :: CONV_T = 1.0e-7_dp

   character(len=256) :: xyz, basis, auxname, arg, mode, flags
   character(len=300) :: line
   type(trc_basis_t) :: bas, aux
   type(trc_pairlist_t) :: pl
   type(error_t) :: err
   type(trc_scf_options_t) :: sopts
   type(trc_scf_result_t) :: scf
   type(trc_linalg_t) :: la
   type(trc_rccsd_options_t) :: ro
   type(trc_rccsd_state_t) :: rst
   type(trc_rccsd_triples_options_t) :: rto
   type(trc_uccsd_ints_t) :: uints
   type(trc_uccsd_ints_options_t) :: uio
   type(trc_uccsd_options_t) :: uo
   type(trc_uccsd_state_t) :: ust
   type(trc_uccsd_triples_options_t) :: uto
   type(trc_uccsd_triples_stats_t) :: tst
   integer, allocatable :: zint(:)
   real(dp), allocatable :: r(:, :), cmo2(:, :, :), eps2(:, :)
   integer :: nat, charge, unpaired, nel, nalpha, nbeta, nfrozen, nmo, s, dev, c, oa, ob, va, vb, np
   integer(int64) :: b_ints, b_amps, b_upd, b_diis, b_t
   real(dp) :: e_t_u, e_t_r, e_case(UCCSD_T_NCASE), sec_t_u, e_ccsd_r, e_mp2_r
   logical :: closed, run_r, run_u, have_r, run_t

   if (command_argument_count() < 5) error stop "usage: uccsd_scale <xyz> <basis> <aux> <charge> <unpaired> [mode] [nfrozen]"
   call get_command_argument(1, xyz)
   call get_command_argument(2, basis)
   call get_command_argument(3, auxname)
   call get_command_argument(4, arg)
   read (arg, *) charge
   call get_command_argument(5, arg)
   read (arg, *) unpaired
   mode = "both"
   if (command_argument_count() >= 6) call get_command_argument(6, mode)
   dev = trc_bind_device(0)

   call read_xyz(trim(xyz), nat, zint, r)
   nfrozen = -1
   if (command_argument_count() >= 7) then
      call get_command_argument(7, arg)
      read (arg, *) nfrozen
   end if
   if (nfrozen < 0) nfrozen = ncore_of(zint)
   flags = ""
   if (command_argument_count() >= 8) call get_command_argument(8, flags)
   run_t = index(flags, "noT") == 0
   nel = sum(zint) - charge
   if (modulo(nel - unpaired, 2) /= 0) error stop "uccsd_scale: electrons and unpaired electrons disagree"
   nalpha = (nel + unpaired)/2
   nbeta = (nel - unpaired)/2
   closed = nalpha == nbeta
   run_r = closed .and. (trim(mode) == "both" .or. trim(mode) == "r")
   run_u = trim(mode) == "both" .or. trim(mode) == "u"
   call trc_basis_from_json(trim(basis), nat, zint, r, bas, err)
   if (err%has_error()) error stop "uccsd_scale: "//err%get_message()
   call trc_basis_from_json(trim(auxname), nat, zint, r, aux, err)
   if (err%has_error()) error stop "uccsd_scale: "//err%get_message()
   call bas%to_device()
   call aux%to_device()
   call pl%build(bas, 1.0e-12_dp)
   call pl%to_device()
   nmo = bas%nao_sph

   call mark("scf start")
   sopts = trc_scf_options_t()
   sopts%unrestricted = .not. closed
   sopts%conv_energy = 1.0e-10_dp
   sopts%conv_density = 1.0e-9_dp
   sopts%conv_diis = 1.0e-9_dp
   sopts%max_iteration = 300
   call trc_scf_run(bas, nalpha, nbeta, sopts, scf)
   if (.not. scf%converged) error stop "uccsd_scale: the SCF did not converge"
   write (line, "(a,a,a,i0,a,i0,a,i0,a,i0,a,i0,a,f20.10)") "scf ", trim(merge("RHF", "UHF", closed)), " nbf ", nmo, &
      " naux ", aux%nao_sph, " nalpha ", nalpha, " nbeta ", nbeta, " nfrozen ", nfrozen, " E ", scf%energy
   call global_logger%info(trim(line))
   call mark("scf end")

   have_r = .false.
   if (run_r) then
      call mark("r ccsd start")
      ro%nocc = nalpha
      ro%nfrozen = nfrozen
      ro%verbose = .true.
      ro%conv_energy = CONV_E
      ro%conv_amplitude = CONV_T
      call trc_rccsd_solve(bas, aux, pl, scf%cmo(:, :, 1), scf%eps(:, 1), ro, la, rst)
      call mark("r ccsd end")
      have_r = rst%result%converged
      e_ccsd_r = rst%result%e_ccsd
      e_mp2_r = rst%result%e_mp2
      write (line, "(a,i0,a,i0,a,i0,a,f20.12,a,f20.12,a,i0,a,f10.4,a,f10.3)") "R dims no ", rst%result%no, " nv ", &
         rst%result%nv, " naux ", rst%result%naux, " E_MP2 ", rst%result%e_mp2, " E_CCSD ", rst%result%e_ccsd, &
         " iterations ", rst%result%iterations, " s/iteration ", &
         sum(rst%result%seconds(2:6))/real(max(1, rst%result%iterations), dp), " integrals s ", rst%result%seconds(1)
      call global_logger%info(trim(line))
      write (line, "(a,f10.3)") "R ints GB ", gb(rints_bytes(rst%ints))
      call global_logger%info(trim(line))
      if (run_t) then
         call mark("r triples start")
         rto%device%verbose = .true.
         call rccsd_triples_finish(rst, err, rto)
         call mark("r triples end")
         if (err%has_error()) call global_logger%warning("R (T): "//err%get_message())
         e_t_r = rst%result%e_t
         write (line, "(a,f20.12,a,f10.3)") "R E(T) ", rst%result%e_t, " seconds ", rst%result%seconds_triples
         call global_logger%info(trim(line))
      end if
      call rst%release()
      call la%release()
      call mark("r done")
   end if

   if (run_u) then
      call mark("u ints start")
      allocate (cmo2(nmo, nmo, 2), eps2(nmo, 2))
      do s = 1, 2
         if (closed) then
            cmo2(:, :, s) = scf%cmo(:, :, 1)
            eps2(:, s) = scf%eps(:, 1)
         else
            cmo2(:, :, s) = scf%cmo(:, :, s)
            eps2(:, s) = scf%eps(:, s)
         end if
      end do
      uio%nalpha = nalpha
      uio%nbeta = nbeta
      uio%nfrozen = nfrozen
      uio%all_blocks = index(flags, "all") > 0
      call uints%build(bas, aux, pl, cmo2, eps2, la, uio)
      if (uints%status%has_error()) error stop "uccsd_scale: "//uints%status%get_message()
      call mark("u ints end")
      oa = uints%spin(UCCSD_ALPHA)%no
      va = uints%spin(UCCSD_ALPHA)%nv
      ob = uints%spin(UCCSD_BETA)%no
      vb = uints%spin(UCCSD_BETA)%nv
      np = uints%naux
      uo%verbose = .true.
      uo%conv_energy = CONV_E
      uo%conv_amplitude = CONV_T
      uo%diis_host = index(flags, "host") > 0
      call mark("u ccsd start")
      call trc_uccsd_solve(uints, uo, la, ust)
      call mark("u ccsd end")
      write (line, "(a,4(i0,a),i0,a,f20.12,a,f20.12,a,i0,a,f10.4,a,i0)") "U dims noa ", oa, " nob ", ob, " nva ", va, &
         " nvb ", vb, " naux ", np, " E_MP2 ", ust%result%e_mp2, " E_CCSD ", ust%result%e_ccsd, " iterations ", &
         ust%result%iterations, " s/iteration ", ust%result%seconds_iteration, " ladder chunk ", ust%result%ladder_chunk
      call global_logger%info(trim(line))
      call global_logger%info("U DIIS history on the host: "//merge("T", "F", ust%result%diis_host))
      b_ints = uints_bytes(uints)
      b_amps = 16_int64*(int(oa, int64)*va + int(ob, int64)*vb + int(oa, int64)**2*va**2 + &
                         int(ob, int64)**2*vb**2 + int(oa, int64)*ob*va*vb)
      b_upd = uccsd_update_bytes(oa, va, ob, vb, np, ust%result%ladder_chunk)
      b_diis = uccsd_diis_history_bytes(oa, va, ob, vb, uo%diis_size, ust%result%diis_host)
      write (line, "(a,5(a,f9.3))") "U formula GB:", " ints ", gb(b_ints), " amplitudes x2 ", gb(b_amps), " update ", &
         gb(b_upd), " diis ", gb(b_diis), "  sum ", gb(b_ints + b_amps + b_upd + b_diis)
      call global_logger%info(trim(line))
      if (ust%result%converged .and. run_t) then
         call mark("u triples start")
         uto%verbose = .true.
         uto%device%verbose = .true.
         call uccsd_triples_run(uints, ust%amps, e_t_u, err, uto, e_case=e_case, seconds=sec_t_u, stats=tst)
         call mark("u triples end")
         if (err%has_error()) call global_logger%warning("U (T): "//err%get_message())
         write (line, "(a,f20.12,a,f10.3)") "U E(T) ", e_t_u, " seconds ", sec_t_u
         call global_logger%info(trim(line))
         b_t = 0
         do c = 1, UCCSD_T_NCASE
            write (line, "(a,a,a,es24.16,6(a,f9.3),a,i0,a,i0)") "U (T) ", UCCSD_T_CASE_NAME(c), " E ", tst%energy(c), &
               " s ", tst%seconds(c), " pack ", tst%seconds_pack(c), " slices ", tst%seconds_slices(c), " gemm ", &
               tst%seconds_gemm(c), " energy ", tst%seconds_energy(c), " GB ", gb(tst%bytes(c)), " slots ", &
               tst%nslot(c), " tiles ", tst%ntiles(c)
            call global_logger%info(trim(line))
            b_t = max(b_t, tst%bytes(c))
         end do
         write (line, "(a,f9.3)") "U (T) formula GB: ints + one amplitude set + largest case ", &
            gb(b_ints + b_amps/2 + b_t)
         call global_logger%info(trim(line))
      else
         e_t_u = 0.0_dp
         e_t_r = 0.0_dp
      end if
      if (have_r) then
         write (line, "(a,3(a,es10.2))") "U - R:", " E_MP2 ", ust%result%e_mp2 - e_mp2_r, " E_CCSD ", &
            ust%result%e_ccsd - e_ccsd_r, " E(T) ", e_t_u - e_t_r
         call global_logger%info(trim(line))
         if (abs(ust%result%e_ccsd - e_ccsd_r) > 1.0e-9_dp .or. abs(e_t_u - e_t_r) > 1.0e-9_dp) then
            call global_logger%error("uccsd_scale: the unrestricted energies differ from the restricted ones")
            error stop 1
         end if
      end if
      call ust%release()
      call uints%release()
      call la%release()
      call mark("u done")
   end if
   call pl%release()
   call aux%release()
   call bas%release()
end program uccsd_scale
