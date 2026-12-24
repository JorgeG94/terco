submodule (trc_run) trc_run_shielding
   !! The CLI side of `--nmr`: what the options alone rule out, the calls into the library and the report (bodies of
   !! `trc_run`). What depends on the basis is asked of the library (`trc_check_nmr`) before the SCF, in app/main.F90.
   use pic_strings, only: to_string
   use trc_app, only: app_element_symbol
   use trc_capi, only: trc_run_nmr, trc_nmr_shieldings
   implicit none

contains

   module subroutine run_nmr_parse(r)
      type(run_t), intent(inout) :: r
      character(len=:), allocatable :: why

      if (.not. r%nmr) return
      why = ""
      if (r%nranks > 1) then
         why = "the response path is not rank-split; run it on a single rank"
      else if (r%rimp2) then
         why = "RI-MP2/double-hybrid shieldings are not implemented"
      else if (r%cc) then
         why = "RI-CCSD shieldings are not implemented"
      else if (r%df) then
         why = "density-fitted shieldings are not implemented"
      else if (len(r%pcm) > 0) then
         why = "the PCM response is not implemented"
      else if (r%mult /= 1) then
         why = "open-shell shieldings are not implemented"
      end if
      if (len(why) > 0) call die_nmr(r, why)
   end subroutine run_nmr_parse

   subroutine die_nmr(r, why)
      !! End the run with the reason `run_nmr_parse` refuses it for. In a routine of its own because nvfortran 26.9
      !! passed a wrong length for a message joined in that routine's call to `run_die`, and printed "terco: -"
      !! (trc_run_cc's `die_options_alone` has the same defect).
      type(run_t), intent(in) :: r
      character(len=*), intent(in) :: why
      call run_die(r, "--nmr: "//why, RUN_CODE_UNSUPPORTED)
   end subroutine die_nmr

   module subroutine run_nmr_execute(r)
      type(run_t), intent(inout) :: r
      real(c_double), allocatable :: sigma(:), dia(:), para(:), iso(:), aniso(:)
      integer :: n

      n = int(r%natm)
      allocate (sigma(9*n), dia(9*n), para(9*n), iso(n), aniso(n))
      call run_api(r, trc_run_nmr(r%h))
      call run_api(r, trc_nmr_shieldings(r%h, int(n, c_int), sigma, dia, para, iso, aniso))
      r%nmr_sigma = reshape(real(sigma, dp), [3, 3, n])
      r%nmr_dia = reshape(real(dia, dp), [3, 3, n])
      r%nmr_para = reshape(real(para, dp), [3, 3, n])
      r%nmr_isotropic = real(iso, dp)
      r%nmr_anisotropy = real(aniso, dp)
      r%nmr_ran = .true.
   end subroutine run_nmr_execute

   module subroutine run_nmr_summary(r)
      type(run_t), intent(in) :: r
      character(len=128) :: line
      character(len=8) :: label
      integer :: ia

      call global_logger%info("")
      call global_logger%info("   nuclear magnetic shielding (GIAO), ppm")
      call global_logger%info("   ------------------------------------------")
      call global_logger%info("     atom         isotropic    anisotropy")
      do ia = 1, size(r%nmr_isotropic)
         label = trim(app_element_symbol(r%z(ia)))//to_string(ia)
         write (line, "(5x,a8,2f14.4)") label, r%nmr_isotropic(ia), r%nmr_anisotropy(ia)
         call global_logger%info(trim(line))
      end do
      call global_logger%info("   ------------------------------------------")
   end subroutine run_nmr_summary

end submodule trc_run_shielding
