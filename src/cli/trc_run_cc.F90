submodule (trc_run) trc_run_cc
   !! The CLI side of RI-CCSD and RI-CCSD(T) (`--riccsd`, `--riccsd-t`,
   !! `--cc-*`): the options, what the method refuses before any work, and the
   !! call into the library (bodies of `trc_run`). A closed shell runs on an RHF
   !! reference and the closed-shell solver; an open shell (`--uhf N`, or an odd
   !! electron count) on the UHF reference and the open-shell solver, on one rank.
   !! Over MPI ranks every rank runs these together (the library shares the (T)
   !! of a closed shell and gives every rank the same result); the report and the
   !! JSON come from rank 0 as for the rest of the CLI.
   use pic_strings, only: to_string
   use trc_rccsd_stream, only: rccsd_stream_tstore_from_env
   use trc_capi, only: trc_set_rccsd, trc_set_rccsd_convergence, trc_set_rccsd_algorithm, trc_set_rccsd_vv_stream, &
                       trc_set_rccsd_vv_shared, trc_set_rccsd_gather, trc_run_rccsd, trc_set_comm, &
                       trc_rccsd_energy, trc_rccsd_dimensions, trc_rccsd_spin_energies, trc_rccsd_spin_dimensions, &
                       trc_energy, trc_core_orbitals, TRC_ERR_NOCONV
   implicit none

   ! An option as the user met it: the flag, and the TOML key that gives the same setting. Literals, so that no
   ! character function result is involved (see ladder_code).
   character(len=*), parameter :: N_ECONV = "--cc-econv ([riccsd] energy_tol)"
   character(len=*), parameter :: N_TCONV = "--cc-tconv ([riccsd] amplitude_tol)"
   character(len=*), parameter :: N_ITER = "--cc-iterations ([riccsd] max_iterations)"
   character(len=*), parameter :: N_DIIS = "--cc-diis ([riccsd] diis_size)"
   character(len=*), parameter :: N_LADDER = "--cc-ladder ([riccsd] ladder)"
   character(len=*), parameter :: N_STREAM = "--cc-vv-stream ([riccsd] vv_stream)"
   character(len=*), parameter :: N_SHARED = "--cc-vv-shared ([riccsd] vv_shared)"
   character(len=*), parameter :: N_GATHER = "--cc-gather ([riccsd] gather)"
   character(len=*), parameter :: N_TRIPLES = "--cc-triples ([riccsd] triples)"
   character(len=*), parameter :: N_BUDGET = "--cc-triples-budget ([riccsd] triples_budget)"
   integer, parameter :: MAX_DIIS = 50
   !! DIIS keeps two copies of the amplitudes per vector, o v + o^2 v^2 doubles each: 50 is far past what helps

contains

   pure integer function ladder_code(word) result(code)
      !! The `--cc-ladder` word as trc_set_rccsd_algorithm's code (0 auto, 1 assembled, 2 direct), -1 for anything
      !! else, in any case. It lower-cases into a fixed-size local and returns an integer. The same job done with
      !! the allocatable-character `run_to_lower_alloc` gave a result 100 characters long with a garbage tail in
      !! this unit on the GPU build (nvfortran 26.5), at a call that is correct and that works in `trc_main`; the
      !! failure came and went with unrelated statements around the call, so no form of it is safe to rely on.
      character(len=*), intent(in) :: word
      character(len=16) :: low
      integer :: i, c

      code = -1
      if (len_trim(word) > len(low)) return
      low = word
      do i = 1, len(low)
         c = iachar(low(i:i))
         if (c >= iachar("A") .and. c <= iachar("Z")) low(i:i) = achar(c + 32)
      end do
      if (low == "auto") then
         code = 0
      else if (low == "assembled") then
         code = 1
      else if (low == "direct") then
         code = 2
      end if
   end function ladder_code

   pure integer function vv_stream_code(word, split_word) result(code)
      !! The `--cc-vv-stream` (and `--cc-vv-shared`, `--cc-gather`) word as `trc_set_rccsd_vv_stream`'s mode (1 on, -1 off,
      !! 0 auto), -2 for anything else, in any case; `--cc-gather` has no on, its caller refuses 1. Fixed-size local and
      !! an integer result, for the reason given at `ladder_code`. `split_word` true: split is a word too (2, `--cc-vv-shared`).
      character(len=*), intent(in) :: word
      logical, intent(in), optional :: split_word
      character(len=16) :: low
      integer :: i, c

      code = -2
      if (len_trim(word) > len(low)) return
      low = word
      do i = 1, len(low)
         c = iachar(low(i:i))
         if (c >= iachar("A") .and. c <= iachar("Z")) low(i:i) = achar(c + 32)
      end do
      if (present(split_word)) then
         if (split_word .and. low == "split") code = 2
      end if
      if (low == "auto") then
         code = 0
      else if (low == "on") then
         code = 1
      else if (low == "off") then
         code = -1
      end if
   end function vv_stream_code

   pure integer function triples_code(word) result(code)
      !! The `--cc-triples` word as trc_set_rccsd_algorithm's `triples_routine` (0 auto, 1 reference, 2 tiled, 3 ijk,
      !! 4 vtile, 5 vblock), -1 for anything else, in any case. Fixed-size local and an integer result, for the reason given at
      !! `ladder_code`.
      character(len=*), intent(in) :: word
      character(len=16) :: low
      integer :: i, c

      code = -1
      if (len_trim(word) > len(low)) return
      low = word
      do i = 1, len(low)
         c = iachar(low(i:i))
         if (c >= iachar("A") .and. c <= iachar("Z")) low(i:i) = achar(c + 32)
      end do
      if (low == "auto") then
         code = 0
      else if (low == "reference") then
         code = 1
      else if (low == "tiled") then
         code = 2
      else if (low == "ijk") then
         code = 3
      else if (low == "vtile") then
         code = 4
      else if (low == "vblock") then
         code = 5
      end if
   end function triples_code

   module subroutine run_cc_parse(r, nfrozen)
      !! Reads `--riccsd`, `--riccsd-t` (which implies `--riccsd`) and the `--cc-*` options. Every combination the
      !! method does not cover is refused here, before the SCF: a correlated step that fails after an hour of SCF is
      !! worse than one that fails on the command line. The library refuses the same cases again for a caller that
      !! does not come through here.
      type(run_t), intent(inout) :: r
      integer, intent(in) :: nfrozen   !! --frozen
      character(len=:), allocatable :: sval, frozen_text
      real(dp) :: gib
      logical :: any_option
      integer :: nalpha, nbeta, nfz
      character(len=6) :: asked   !! the option that needs the gradient, for the refusals

      r%cc_triples = r%cli%is_set("riccsd-t")
      r%cc = r%cli%is_set("riccsd") .or. r%cc_triples
      any_option = r%cli%is_set("cc-econv") .or. r%cli%is_set("cc-tconv") .or. r%cli%is_set("cc-iterations") .or. &
                   r%cli%is_set("cc-diis") .or. r%cli%is_set("cc-ladder") .or. r%cli%is_set("cc-triples") .or. &
                   r%cli%is_set("cc-vv-stream") .or. r%cli%is_set("cc-vv-shared") .or. &
                   r%cli%is_set("cc-gather") .or. &
                   r%cli%is_set("cc-triples-budget")
      if (.not. r%cc) then
         if (any_option) then
            call die_options_alone(r)
         end if
         return
      end if
      if (r%cli%is_set("rimp2")) call run_die(r, "--riccsd and --rimp2 cannot be combined: the RI-MP2 correlation "// &
                                          "energy of the same reference is part of the --riccsd report")
      if (len(r%func) > 0) call run_die(r, "--riccsd needs a Hartree-Fock reference; --func "//r%func// &
                                    " is a Kohn-Sham one (a double hybrid has its own MP2 part)")
      if (r%hessian) call run_die(r, "--riccsd cannot be combined with --hessian or --opt-freq: the RI-CCSD Hessian "// &
                                  "is not implemented (--grad and --opt are, on a closed shell)")
      asked = merge("--opt ", "--grad", r%opt)
      if ((r%grad .or. r%opt) .and. r%uhf /= 0) then
         call run_die(r, trim(asked)//": the open-shell RI-CCSD (--uhf "//to_string(r%uhf)// &
                      ") has no analytic gradient; only a closed shell has")
      end if
      if (r%ecp_core > 0) call run_die(r, "--riccsd does not support an effective core potential")
      ! r%uhf unpaired electrons, all alpha (the SCF's own rule): a closed shell has nalpha = nbeta = nelec/2
      nalpha = (r%nelec + r%uhf)/2
      nbeta = (r%nelec - r%uhf)/2
      ! The frozen core the library will take: --frozen, or for -1 the elements' own count (trc_capi's rule, ECPs are
      ! refused above), resolved here so that what it leaves is refused before the SCF rather than after it
      nfz = nfrozen
      frozen_text = "--frozen "//to_string(nfrozen)
      if (nfz < 0) then
         nfz = sum(trc_core_orbitals(real(r%z, dp)))
         frozen_text = "the frozen core by element ("//to_string(nfz)//" orbitals)"
      end if
      if (nfz >= nalpha) call run_die(r, frozen_text//" leaves no correlated orbital: this molecule has "// &
                                      to_string(nalpha)//" occupied orbitals")
      if (r%uhf /= 0) then
         ! Fewer than two correlated electrons in all (the H atom; Li, Na with the core frozen) run and give exactly
         ! zero; a spin emptied while the other keeps two or more is not supported yet (trc_uccsd_ints)
         if (nfz > nbeta) then
            call run_die(r, frozen_text//" is more than the "//to_string(nbeta)//" occupied orbitals of the beta "// &
                         "spin of this open shell")
         else if (nbeta == 0 .and. nalpha - nfz >= 2) then
            call run_die(r, "this open shell (--uhf "//to_string(r%uhf)//") has no beta electron and "// &
                         to_string(nalpha - nfz)//" correlated alpha ones; a spin without an active occupied "// &
                         "orbital is not supported yet")
         else if (nbeta > 0 .and. nfz == nbeta .and. nalpha - nfz >= 2) then
            call run_die(r, frozen_text//" leaves the beta spin of this open shell no correlated orbital (it has "// &
                         to_string(nbeta)//" occupied) while the alpha spin keeps "//to_string(nalpha - nfz)// &
                         "; a spin without one is not supported yet")
         end if
         if (r%nranks > 1) call run_die(r, "--riccsd on an open shell (--uhf "//to_string(r%uhf)//") runs on one "// &
                                        "rank only; this run has "//to_string(r%nranks))
      end if
      ! What the closed-shell RI-CCSD and RI-CCSD(T) gradients do not take, before the SCF;
      ! trc_check_rccsd_gradient names the rest.
      if (r%grad .or. r%opt) then
         if (len(r%pcm) > 0) call run_die(r, trim(asked)//": the RI-CCSD gradient does not take a --pcm reference")
         if (r%df) call run_die(r, trim(asked)//": the RI-CCSD gradient does not take a --df reference")
         if (r%cli%is_set("restart")) call run_die(r, trim(asked)//": the RI-CCSD gradient does not take a "// &
                                                      "--restart SCF")
         if (r%nranks > 1) call run_die(r, trim(asked)//": the RI-CCSD gradient runs on one rank only")
      end if
      if (len(r%pcm) > 0 .and. r%rank0) then
         call global_logger%warning("--riccsd over a --pcm reference: the correlation is computed on the orbitals of "// &
                                    "the solvated SCF and has no solvent response of its own (as --rimp2)")
      end if
      if (r%cli%is_set("cc-econv")) then
         call r%cli%get("cc-econv", r%cc_econv, r%err)
         call run_check(r, N_ECONV)
         if (.not. (r%cc_econv > 0.0_dp .and. r%cc_econv <= huge(1.0_dp))) call run_die(r, N_ECONV//" must be positive")
      end if
      if (r%cli%is_set("cc-tconv")) then
         call r%cli%get("cc-tconv", r%cc_tconv, r%err)
         call run_check(r, N_TCONV)
         if (.not. (r%cc_tconv > 0.0_dp .and. r%cc_tconv <= huge(1.0_dp))) call run_die(r, N_TCONV//" must be positive")
      end if
      if (r%cli%is_set("cc-iterations")) then
         call r%cli%get("cc-iterations", r%cc_iterations, r%err)
         call run_check(r, N_ITER)
         if (r%cc_iterations < 1) call run_die(r, N_ITER//" must be at least 1")
      end if
      if (r%cli%is_set("cc-diis")) then
         call r%cli%get("cc-diis", r%cc_diis, r%err)
         call run_check(r, N_DIIS)
         if (r%cc_diis < 1 .or. r%cc_diis > MAX_DIIS) call run_die(r, N_DIIS//" must be between 1 (DIIS off) and "// &
                                                                to_string(MAX_DIIS)//": each vector costs two copies "// &
                                                                "of the amplitudes")
      end if
      if (r%cli%is_set("cc-ladder")) then
         call r%cli%get("cc-ladder", sval, r%err)
         call run_check(r, N_LADDER)
         r%cc_ladder = ladder_code(sval)
         if (r%cc_ladder < 0) call run_die(r, N_LADDER//" must be auto, assembled or direct, got '"//trim(sval)//"'")
         if (r%uhf /= 0 .and. r%cc_ladder /= 0) call run_die(r, N_LADDER//" assembled and direct are closed-shell "// &
                                                          "ladders; an open shell (--uhf "//to_string(r%uhf)// &
                                                          ") runs its own chunked ladder: use auto")
      end if
      if (r%cli%is_set("cc-vv-stream")) then
         call r%cli%get("cc-vv-stream", sval, r%err)
         call run_check(r, N_STREAM)
         r%cc_vv_stream = vv_stream_code(sval)
         if (r%cc_vv_stream < -1) call run_die(r, N_STREAM//" must be on, off or auto, got '"//trim(sval)//"'")
         if (r%uhf /= 0 .and. r%cc_vv_stream == 1) call run_die(r, N_STREAM//" on is a closed-shell option; an "// &
                                                              "open shell (--uhf "//to_string(r%uhf)//") builds its own "// &
                                                              "integrals: use auto or off")
         if (r%cc_vv_stream == 1 .and. r%cc_ladder > 0) then
            call run_die(r, N_STREAM//" on needs the half ladder form: the assembled and direct forms read (vv|P) whole "// &
                         "on the device (--cc-ladder auto)")
         end if
      end if
      if (r%cli%is_set("cc-vv-shared")) then
         call r%cli%get("cc-vv-shared", sval, r%err)
         call run_check(r, N_SHARED)
         r%cc_vv_shared = vv_stream_code(sval, split_word=.true.)
         if (r%cc_vv_shared < -1) call run_die(r, N_SHARED//" must be on, off, split or auto, got '"//trim(sval)//"'")
         if (r%uhf /= 0 .and. r%cc_vv_shared > 0) call run_die(r, N_SHARED//" on is a closed-shell option; an "// &
                                                              "open shell (--uhf "//to_string(r%uhf)//") builds its own "// &
                                                              "integrals: use auto or off")
      end if
      if (r%cli%is_set("cc-gather")) then
         call r%cli%get("cc-gather", sval, r%err)
         call run_check(r, N_GATHER)
         r%cc_gather = vv_stream_code(sval)
         if (r%cc_gather == 1 .or. r%cc_gather < -1) then
            call run_die(r, N_GATHER//" must be auto or off, got '"//trim(sval)//"'")
         end if
      end if
      if (r%cli%is_set("cc-triples")) then
         if (.not. r%cc_triples) call run_die(r, N_TRIPLES//" needs --riccsd-t ([correlation] method = 'ri-ccsd(t)')")
         call r%cli%get("cc-triples", sval, r%err)
         call run_check(r, N_TRIPLES)
         r%cc_triples_routine = triples_code(sval)
         if (r%cc_triples_routine < 0) call run_die(r, N_TRIPLES//" must be auto, reference, tiled, ijk, vtile or vblock, got '"// &
                                                    trim(sval)//"'")
         if (r%uhf /= 0 .and. r%cc_triples_routine >= 2) call run_die(r, N_TRIPLES//" tiled, ijk, vtile and vblock are "// &
                                                                    "closed-shell routines; an open shell (--uhf "// &
                                                                    to_string(r%uhf)//") has auto (its GEMM "// &
                                                                    "routine) and reference")
         if (r%nranks > 1 .and. (r%cc_triples_routine == 1 .or. r%cc_triples_routine == 2)) then
            call run_die(r, N_TRIPLES//" reference and tiled run on one rank; over "//to_string(r%nranks)// &
                         " ranks the (T) is shared by ijk, vtile and vblock (auto picks ijk)")
         end if
      end if
      ! --cc-gather off leaves the converged amplitudes as the ranks' slabs, which only the vblock (T) reads: an explicit
      ! ijk or vtile would be refused after the whole RI-CCSD, so it is refused here. With --cc-diis 1 there is no slab
      ! route and off changes nothing
      if (r%nranks > 1 .and. r%cc_gather == -1 .and. r%cc_triples .and. r%cc_diis /= 1 .and. &
          (r%cc_triples_routine == 3 .or. r%cc_triples_routine == 4)) then
         call run_die(r, N_GATHER//" off leaves the amplitudes as the ranks' slabs, which only the vblock (T) reads: use "// &
                      N_TRIPLES//" vblock or auto")
      end if
      if (r%cli%is_set("cc-triples-budget")) then
         if (.not. r%cc_triples) call run_die(r, N_BUDGET//" needs --riccsd-t ([correlation] method = 'ri-ccsd(t)')")
         call r%cli%get("cc-triples-budget", gib, r%err)
         call run_check(r, N_BUDGET)
         ! Any positive size is a budget: one below a single triple of the routine that runs (48 o^3 bytes tiled,
         ! 24 v^3 bytes ijk) is how the (T) refusal is reached.
         if (.not. (gib > 0.0_dp .and. gib <= 1.0e6_dp)) call run_die(r, N_BUDGET//" must be positive and at "// &
                                                                      "most 1e6 GiB")
         r%cc_budget_mib = gib*1024.0_dp
      end if
   end subroutine run_cc_parse

   module subroutine run_cc_configure(r, nfrozen, aux_block)
      !! The library's RI-CCSD settings from the parsed options. The solver settings are passed only when one was
      !! given, so the library's defaults (1e-8, 1e-6, 100 iterations, DIIS 8) stand otherwise.
      type(run_t), intent(in) :: r
      integer, intent(in) :: nfrozen, aux_block

      call run_api(r, trc_set_rccsd(r%h, merge(1_c_int, 0_c_int, r%cc_triples), int(nfrozen, c_int), &
                                    int(aux_block, c_int)))
      if (r%cc_econv > 0.0_dp .or. r%cc_tconv > 0.0_dp .or. r%cc_iterations > 0 .or. r%cc_diis > 0) then
         call run_api(r, trc_set_rccsd_convergence(r%h, real(r%cc_econv, c_double), real(r%cc_tconv, c_double), &
                                                   int(r%cc_iterations, c_int), int(r%cc_diis, c_int)))
      end if
      if (r%cc_vv_stream /= 0) call run_api(r, trc_set_rccsd_vv_stream(r%h, int(r%cc_vv_stream, c_int)))
      if (r%cc_vv_shared /= 0) call run_api(r, trc_set_rccsd_vv_shared(r%h, int(r%cc_vv_shared, c_int)))
      if (r%cc_gather /= 0) call run_api(r, trc_set_rccsd_gather(r%h, int(r%cc_gather, c_int)))
      if (r%cc_ladder /= 0 .or. r%cc_triples_routine /= 0 .or. r%cc_budget_mib > 0.0_dp) then
         call run_api(r, trc_set_rccsd_algorithm(r%h, int(r%cc_ladder, c_int), int(r%cc_triples_routine, c_int), &
                                                 real(r%cc_budget_mib, c_double)))
      end if
   end subroutine run_cc_configure

   subroutine die_options_alone(r)
      !! The refusal of `--cc-*` options given without `--riccsd`, in a routine of its own.
      !!
      !! Written in `run_cc_parse`, where it is the first `run_die` call, nvfortran 26.9 passed `run_die` a wrong
      !! length for the message whatever the message was (a concatenation, one named constant, a local variable of
      !! the exact length, a thirteen-character literal): about twenty characters too long on x86 (the text, a null,
      !! neighbouring constants), an uninitialised value on aarch64 (757101167, then FTN-F-STR_MALLOC or a crash in
      !! the string copy). The later `run_die` calls of that routine are not affected, and 26.5 did neither. Called
      !! from here the length is right on both. The CLI check looks for the text and for a null in every refusal.
      type(run_t), intent(in) :: r

      call run_die(r, "the --cc-* options (the [riccsd] table) need --riccsd or --riccsd-t ([correlation] method = "// &
                   "'ri-ccsd' or 'ri-ccsd(t)')")
   end subroutine die_options_alone

   subroutine keep_message(r)
      !! The library's last message into `r%cc_message`, copied by hand (no character function result)
      type(run_t), intent(inout) :: r
      integer, parameter :: MSG_LEN = 512
      character(kind=c_char) :: buffer(MSG_LEN)
      integer(c_int) :: rc
      integer :: i

      r%cc_message = ""
      rc = trc_message(r%h, buffer, int(size(buffer), c_int))
      if (rc /= TRC_OK) return
      do i = 1, size(buffer)
         if (buffer(i) == achar(0)) exit
         r%cc_message(i:i) = buffer(i)
      end do
   end subroutine keep_message

   module subroutine run_cc_execute(r)
      !! Runs RI-CCSD(T) on the SCF the handle holds. A refusal stops the run with the library's message. A CCSD
      !! that did not converge is not a refusal: its last iterate is read and kept, `r%cc_converged` is false, and
      !! the summary and the JSON say so before the run ends with a failure status. A (T) that failed after a
      !! converged CCSD is kept the same way (`r%cc_t_failed`): the CCSD energies are still a result.
      type(run_t), intent(inout) :: r
      integer(c_int) :: status, rc, flag_converged, flag_triples, flag_open
      integer :: tstore_mode
      character(len=200) :: tstore_text
      logical :: lend_comm

      ! The store-fed (T) is collective and takes only the communicator the run was given (a world made inside
      ! the library is a collective duplicate), so one process hands it its own for this call alone: a context
      ! that keeps a communicator sends every later run (Hessian, response, gradients) down its collective path.
      call rccsd_stream_tstore_from_env(tstore_mode, tstore_text)
      lend_comm = r%nranks == 1 .and. r%cc_triples .and. r%uhf == 0 .and. tstore_mode == 1
      if (lend_comm) call run_api(r, trc_set_comm(r%h, int(r%wcomm%fortran_handle(), c_int)))
      status = trc_run_rccsd(r%h)
      if (lend_comm) call run_api(r, trc_set_comm(r%h, -1_c_int))
      call keep_message(r)
      flag_converged = 0
      flag_triples = 0
      rc = trc_rccsd_energy(r%h, r%cc_e_mp2, r%cc_e_ccsd, r%cc_e_t, r%cc_t1_diagnostic, r%cc_niter, &
                            flag_converged, flag_triples)
      if (status == TRC_OK .or. status == TRC_ERR_NOCONV) then
         call run_api(r, rc)
      else if (rc /= TRC_OK .or. flag_converged == 0) then
         call run_api(r, status)
      else
         r%cc_t_failed = .true.
      end if
      rc = trc_rccsd_dimensions(r%h, r%cc_nfrozen, r%cc_nactive, r%cc_nvirtual, r%cc_naux)
      call run_api(r, rc)
      rc = trc_rccsd_spin_dimensions(r%h, r%cc_nactive_spin(1), r%cc_nactive_spin(2), r%cc_nvirtual_spin(1), &
                                     r%cc_nvirtual_spin(2))
      call run_api(r, rc)
      rc = trc_rccsd_spin_energies(r%h, flag_open, r%cc_e_mp2_spin(1), r%cc_e_mp2_spin(2), r%cc_e_mp2_spin(3), &
                                   r%cc_e_t_spin(1), r%cc_e_t_spin(2), r%cc_e_t_spin(3), r%cc_e_t_spin(4))
      call run_api(r, rc)
      r%cc_open = flag_open /= 0
      r%cc_ran = .true.
      r%cc_converged = flag_converged /= 0
      r%cc_has_triples = flag_triples /= 0
      if (r%cc_converged) call run_api(r, trc_energy(r%h, r%etot_total))
   end subroutine run_cc_execute

end submodule trc_run_cc
