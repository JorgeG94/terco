module trc_uccsd_triples
   !!
   !! The perturbative triples (T) of open-shell (UHF reference) RI-CCSD(T): the entry point, and the HOST REFERENCE.
   !!
   !! The reference is pyscf's cc/uccsd_t_slow.py (Apache-2.0, Qiming Sun) written out in loops, kept on purpose in its
   !! source's form (every index free, full six-index arrays) so that it shares nothing with the device routine of
   !! trc_uccsd_triples_dev, which it checks. Four spin cases (lower case alpha, upper case beta):
   !!
   !!   aaa  W(ijk,abc) = sum_e t2aa(i,j,a,e) (kc|eb) - sum_m t2aa(m,k,b,c) (ia|jm),   V = (jb|kc) t1a(i,a)
   !!        E += sum P6(W + V) r6(W) / D3                  (P6: the six simultaneous permutations, r6: the signed
   !!                                                        occupied ones; pyscf's p6 and r6)
   !!   bbb  W = sum_e t2bb(i,j,a,e) (kc|eb) - sum_m t2bb(i,m,a,b) (kc|jm),  V = (jb|kc) t1b(i,a), the same sum
   !!   baa  (pyscf's name: I beta, j < k alpha; here aab) W(I,j,k,A,b,c) =
   !!          2 t2ab(j,I,e,A) (kc|eb) + 2 t2ab(j,I,b,E) (kc|EA) + t2aa(j,k,b,e) (IA|ec)
   !!        - 2 t2ab(m,I,b,A) (kc|jm) - 2 t2ab(j,M,b,A) (kc|IM) - t2aa(j,m,b,c) (IA|km)     (e, E, m, M summed)
   !!        V = (jb|kc) t1b(I,A) + 2 (kc|IA) t1a(j,b);   R = (1 + P_jk,bc)(1 - P_jk) W;   E += sum (W + V) R / D3
   !!   bba  (here abb) the same with the spins exchanged (pyscf's bba block, t2ab read transposed)
   !!   E(T) = (E_aaa + E_bbb + E_aab + E_abb) / 4
   !!
   !! The f_ov terms of V are left out: CANONICAL UHF orbitals (f_ov = 0) are assumed, as everywhere in
   !! trc_uccsd_inter. The integrals are the fitted ones of `ints`: the dense blocks it holds, and the blocks with
   !! three virtual indices built here, for the call, from the factors ((ia|bc) = sum_P b_ov(i,a;P) b_vv(b,c;P)).
   !!
   !! COST AND SIZE: o^3 v^4 loops and two o^3 v^3 arrays per case on the host, plus the o v^3 blocks. Small systems
   !! only: a case whose six-index array passes 2^31-1 elements is refused, and so is one whose arrays the host cannot
   !! allocate (a status, not an abort). It reads the HOST copies of `ints` and `amps` (current after `ints%build`;
   !! after `amps%pull` if the amplitudes were changed on the device).
   !!
   !! DISPATCH. `uccsd_triples_run` runs the GEMM routine of trc_uccsd_triples_dev (`opts%use_device`, the default in
   !! EVERY build: its kernels are `do concurrent` and its contractions GEMMs, so a host build runs it on the CPU) or
   !! this reference, and fills the per-case energies either way.
   use pic_types, only: dp, int32, int64
   use pic_timer, only: timer_type
   use pic_logger, only: global_logger
   use pic_strings, only: to_string
   use pic_blas_interfaces, only: pic_gemm_x
   use trc_error, only: error_t, ERROR_VALIDATION
   use trc_device_memory, only: device_memory_set_cap
   use trc_uccsd_ints, only: trc_uccsd_ints_t, UCCSD_ALPHA, UCCSD_BETA
   use trc_uccsd_inter, only: trc_uccsd_amps_t
   use trc_uccsd_triples_dev, only: trc_uccsd_triples_dev_options_t, trc_uccsd_triples_stats_t, uccsd_triples_dev_run, &
                                    uccsd_triples_dev_triple_bytes, &
                                    UCCSD_T_AAA, UCCSD_T_BBB, UCCSD_T_AAB, UCCSD_T_ABB, UCCSD_T_NCASE
   implicit none
   private

   public :: trc_uccsd_triples_options_t, uccsd_triples_run, uccsd_triples_reference, uccsd_triples_triple_bytes

   type :: trc_uccsd_triples_options_t
      !! Plain values only
      logical :: use_device = .true.
      !! the GEMM routine of trc_uccsd_triples_dev, the default in every build (named for the device, it runs on the CPU
      !! in a host build); false: the host reference, the cross-check for small systems
      logical :: verbose = .false.                 !! one line with E(T), its parts and the wall time
      type(trc_uccsd_triples_dev_options_t) :: device = trc_uccsd_triples_dev_options_t()
      !! tile budget, forced tile, slice cache of the device routine (flang wants the default spelled out)
      integer(int64) :: device_free_cap = 0_int64
      !! TEST HOOK: above 0, the free device memory every size check of the call sees, in bytes (trc_device_memory)
   end type trc_uccsd_triples_options_t

contains

   subroutine uccsd_triples_run(ints, amps, e_t, status, opts, e_case, seconds, stats)
      !! E(T) in Hartree, from the device routine or the host reference (`opts%use_device`); `e_case` the four spin
      !! cases (UCCSD_T_AAA..UCCSD_T_ABB), `stats` the device routine's counters (zeros for the reference). A refusal
      !! leaves `e_t` = 0 and the reason in `status`. Integrals with fewer than two correlated electrons
      !! (`ints%uncorrelated()`) give 0 from either routine without running it.
      type(trc_uccsd_ints_t), intent(in) :: ints
      type(trc_uccsd_amps_t), intent(in) :: amps
      real(dp), intent(out) :: e_t
      type(error_t), intent(out) :: status
      type(trc_uccsd_triples_options_t), intent(in), optional :: opts
      real(dp), intent(out), optional :: e_case(UCCSD_T_NCASE)
      real(dp), intent(out), optional :: seconds
      type(trc_uccsd_triples_stats_t), intent(out), optional :: stats

      type(trc_uccsd_triples_options_t) :: o
      type(trc_uccsd_triples_stats_t) :: st
      type(timer_type) :: clock
      real(dp) :: parts(UCCSD_T_NCASE)
      character(len=300) :: line

      if (present(opts)) o = opts
      parts = 0.0_dp
      call clock%start()
      call device_memory_set_cap(o%device_free_cap)
      if (ints%uncorrelated()) then
         ! fewer than two correlated electrons: E(T) is exactly zero and nothing was formed (trc_uccsd_ints)
         e_t = 0.0_dp
      else if (o%use_device) then
         call uccsd_triples_dev_run(ints, amps, e_t, status, o%device, st)
         parts = st%energy
      else
         call uccsd_triples_reference(ints, amps, e_t, status, parts)
      end if
      call device_memory_set_cap(0_int64)
      if (present(e_case)) e_case = parts
      if (present(seconds)) seconds = clock%get_elapsed_time()
      if (present(stats)) stats = st
      if (status%has_error() .or. .not. o%verbose) return
      write (line, "(a,a,a,f20.12,a,4es12.4,a,f9.3,a)") "  uccsd (T) ", trim(merge("default  ", "reference", o%use_device)), &
         ": E(T) ", e_t, "  (aaa bbb aab abb", parts, ")  ", clock%get_elapsed_time(), " s"
      call global_logger%info(trim(line))
   end subroutine uccsd_triples_run

   subroutine uccsd_triples_reference(ints, amps, e_t, status, e_case)
      !! E(T) from the host copies (module header); `e_case` the four spin cases, each already divided by 4
      type(trc_uccsd_ints_t), intent(in) :: ints
      type(trc_uccsd_amps_t), intent(in) :: amps
      real(dp), intent(out) :: e_t
      type(error_t), intent(out) :: status
      real(dp), intent(out), optional :: e_case(UCCSD_T_NCASE)

      real(dp) :: parts(UCCSD_T_NCASE)
      character(len=:), allocatable :: why
      integer :: noa, nob, nva, nvb, c, ierr

      e_t = 0.0_dp
      parts = 0.0_dp
      if (present(e_case)) e_case = 0.0_dp
      why = reference_refusal(ints, amps)
      if (len(why) > 0) then
         call status%set(ERROR_VALIDATION, "trc_uccsd_triples: "//why)
         return
      end if
      noa = amps%noa
      nob = amps%nob
      nva = amps%nva
      nvb = amps%nvb
      ierr = 0
      associate (sa => ints%spin(UCCSD_ALPHA), sb => ints%spin(UCCSD_BETA))
         if (noa >= 3 .and. ierr == 0) call ref_same(noa, nva, ints%naux, sa%b_ov, sa%b_vv, sa%ooov, sa%ovov, amps%t1a, &
                                                     amps%t2aa, sa%eps_o, sa%eps_v, .false., parts(UCCSD_T_AAA), ierr)
         if (nob >= 3 .and. ierr == 0) call ref_same(nob, nvb, ints%naux, sb%b_ov, sb%b_vv, sb%ooov, sb%ovov, amps%t1b, &
                                                     amps%t2bb, sb%eps_o, sb%eps_v, .true., parts(UCCSD_T_BBB), ierr)
         if (noa >= 2 .and. ierr == 0) call ref_mixed(noa, nva, nob, nvb, ints%naux, sa%b_ov, sa%b_vv, sa%ooov, &
                                                      sa%ovov, amps%t1a, amps%t2aa, sa%eps_o, sa%eps_v, sb%b_ov, &
                                                      sb%b_vv, amps%t1b, sb%eps_o, sb%eps_v, ints%ooov_ab, &
                                                      ints%ooov_ba, amps%t2ab, ints%ovov_ab, .false., &
                                                      parts(UCCSD_T_AAB), ierr)
         if (nob >= 2 .and. ierr == 0) call ref_mixed(nob, nvb, noa, nva, ints%naux, sb%b_ov, sb%b_vv, sb%ooov, &
                                                      sb%ovov, amps%t1b, amps%t2bb, sb%eps_o, sb%eps_v, sa%b_ov, &
                                                      sa%b_vv, amps%t1a, sa%eps_o, sa%eps_v, ints%ooov_ba, &
                                                      ints%ooov_ab, amps%t2ab, ints%ovov_ab, .true., &
                                                      parts(UCCSD_T_ABB), ierr)
      end associate
      if (ierr /= 0) then
         call status%set(ERROR_VALIDATION, "trc_uccsd_triples: the host reference could not allocate its six-index "// &
                         "arrays (two of o^3 v^3 doubles per spin case) on this host: use the default routine")
         return
      end if
      parts = 0.25_dp*parts
      do c = 1, UCCSD_T_NCASE
         e_t = e_t + parts(c)
      end do
      if (present(e_case)) e_case = parts
      if (.not. abs(e_t) <= huge(1.0_dp)) then
         e_t = 0.0_dp
         call status%set(ERROR_VALIDATION, "trc_uccsd_triples: E(T) is NaN or infinite (a zero denominator or a "// &
                         "non-finite amplitude or integral)")
      end if
   end subroutine uccsd_triples_reference

   function reference_refusal(ints, amps) result(why)
      !! Empty when the reference can run, else the reason
      type(trc_uccsd_ints_t), intent(in) :: ints
      type(trc_uccsd_amps_t), intent(in) :: amps
      character(len=:), allocatable :: why
      integer(int64) :: oa, ob, va, vb, biggest

      why = ""
      if (ints%stamp == 0 .or. .not. allocated(ints%spin(UCCSD_ALPHA)%b_vv) .or. &
          .not. allocated(ints%spin(UCCSD_BETA)%b_vv) .or. .not. allocated(ints%ovov_ab)) then
         why = "the integral blocks are empty (no successful build)"
         return
      end if
      if (.not. allocated(amps%t1a) .or. .not. allocated(amps%t2ab)) then
         why = "the amplitudes are not allocated"
         return
      end if
      if (amps%noa /= ints%spin(UCCSD_ALPHA)%no .or. amps%nva /= ints%spin(UCCSD_ALPHA)%nv .or. &
          amps%nob /= ints%spin(UCCSD_BETA)%no .or. amps%nvb /= ints%spin(UCCSD_BETA)%nv) then
         why = "the amplitudes and the integrals differ in their orbital counts"
         return
      end if
      oa = amps%noa
      ob = amps%nob
      va = amps%nva
      vb = amps%nvb
      biggest = max(oa**3*va**3, ob**3*vb**3, ob*oa*oa*vb*va*va, oa*ob*ob*va*vb*vb, oa*va**3, ob*vb**3)
      if (biggest > int(huge(0_int32), int64)) then
         why = "the host reference holds o^3 v^3 arrays and is for small systems only: "//to_string(biggest)// &
               " elements pass 2^31-1 (use the default routine)"
      end if
   end function reference_refusal

   subroutine fill_ovvv(no, nv, nv2, naux, b_ov, b_vv, ovvv)
      !! (ia|bc) = sum_P b_ov(i,a;P) b_vv(b,c;P), the b_vv of the same spin or the other (nv2 its virtual count), by the
      !! host BLAS (no array intrinsic: nvfortran -stdpar may offload one); `ovvv` is (no, nv, nv2, nv2) in the caller
      integer, intent(in) :: no, nv, nv2, naux
      real(dp), intent(in) :: b_ov(no*nv, naux), b_vv(nv2*nv2, naux)
      real(dp), intent(out) :: ovvv(no*nv, nv2*nv2)

      call pic_gemm_x("N", "T", no*nv, nv2*nv2, naux, 1.0_dp, b_ov, no*nv, b_vv, nv2*nv2, 0.0_dp, ovvv, no*nv)
   end subroutine fill_ovvv

   ! TODO(JORGE): fix: 14 dummy arguments, over archcheck's limit of 8 (in the baseline); bundle them
   subroutine ref_same(no, nv, naux, b_ov, b_vv, ooov, ovov, t1, t2, eps_o, eps_v, beta_form, et, ierr)
      !! sum P6(W + V) r6(W) / D3 of pyscf's aaa block (`beta_form` false) or bbb block (true: its hole term is
      !! written as -sum_m t2(i,m,a,b) (kc|jm)); not yet divided by 4. `ierr` is nonzero (and `et` 0) when the host
      !! cannot allocate the arrays
      integer, intent(in) :: no, nv, naux
      real(dp), intent(in) :: b_ov(no*nv, naux), b_vv(nv*nv, naux), ooov(no, no, no, nv), ovov(no, nv, no, nv)
      real(dp), intent(in) :: t1(no, nv), t2(no, no, nv, nv), eps_o(no), eps_v(nv)
      logical, intent(in) :: beta_form
      real(dp), intent(out) :: et
      integer, intent(out) :: ierr

      real(dp), allocatable :: ovvv(:, :, :, :), w(:, :, :, :, :, :), wv(:, :, :, :, :, :)
      integer :: i, j, k, a, b, c, e, m
      real(dp) :: s, p6, r6, d3

      et = 0.0_dp
      ! the two six-index arrays are what may not fit: their failure is a status, not an abort
      allocate (w(no, no, no, nv, nv, nv), stat=ierr)
      if (ierr == 0) allocate (wv(no, no, no, nv, nv, nv), stat=ierr)
      if (ierr /= 0) return
      allocate (ovvv(no, nv, nv, nv))
      call fill_ovvv(no, nv, nv, naux, b_ov, b_vv, ovvv)
      do c = 1, nv
         do b = 1, nv
            do a = 1, nv
               do k = 1, no
                  do j = 1, no
                     do i = 1, no
                        s = 0.0_dp
                        do e = 1, nv
                           s = s + t2(i, j, a, e)*ovvv(k, c, e, b)
                        end do
                        do m = 1, no
                           if (beta_form) then
                              s = s - t2(i, m, a, b)*ooov(j, m, k, c)   ! (kc|jm) = ooov(j,m,k,c)
                           else
                              s = s - t2(m, k, b, c)*ooov(j, m, i, a)   ! (ia|jm) = ooov(j,m,i,a)
                           end if
                        end do
                        w(i, j, k, a, b, c) = s
                        wv(i, j, k, a, b, c) = s + ovov(j, b, k, c)*t1(i, a)
                     end do
                  end do
               end do
            end do
         end do
      end do
      do c = 1, nv
         do b = 1, nv
            do a = 1, nv
               do k = 1, no
                  do j = 1, no
                     do i = 1, no
                        ! pyscf's p6: t + t(kij,cab) + t(jki,bca) + t(ikj,acb) + t(kji,cba) + t(jik,bac)
                        p6 = wv(i, j, k, a, b, c) + wv(k, i, j, c, a, b) + wv(j, k, i, b, c, a) + &
                             wv(i, k, j, a, c, b) + wv(k, j, i, c, b, a) + wv(j, i, k, b, a, c)
                        ! r6: w + w(jki) + w(kij) - w(kji) - w(ikj) - w(jik), virtuals fixed
                        r6 = w(i, j, k, a, b, c) + w(j, k, i, a, b, c) + w(k, i, j, a, b, c) - &
                             w(k, j, i, a, b, c) - w(i, k, j, a, b, c) - w(j, i, k, a, b, c)
                        d3 = eps_o(i) + eps_o(j) + eps_o(k) - eps_v(a) - eps_v(b) - eps_v(c)
                        et = et + p6*r6/d3
                     end do
                  end do
               end do
            end do
         end do
      end do
   end subroutine ref_same

   ! TODO(JORGE): fix: 25 dummy arguments, over archcheck's limit of 8 (in the baseline); bundle them
   subroutine ref_mixed(nop, nvp, nos, nvs, naux, b_ov_p, b_vv_p, ooov_p, ovov_p, t1p, t2pp, eps_op, eps_vp, b_ov_s, &
                        b_vv_s, t1s, eps_os, eps_vs, ooov_ps, ooov_sp, t2ab, ovov_ab, swap, et, ierr)
      !! sum (W + V) R / D3 of pyscf's baa block (pair alpha: aab) or bba block (`swap`, pair beta: abb), indices
      !! (I, j, k, A, b, c) with I the single-spin occupied orbital; not yet divided by 4. `ierr` is nonzero (and `et`
      !! 0) when the host cannot allocate the arrays
      integer, intent(in) :: nop, nvp, nos, nvs, naux
      real(dp), intent(in) :: b_ov_p(nop*nvp, naux), b_vv_p(nvp*nvp, naux), ooov_p(nop, nop, nop, nvp)
      real(dp), intent(in) :: ovov_p(nop, nvp, nop, nvp), t1p(nop, nvp), t2pp(nop, nop, nvp, nvp), eps_op(nop), eps_vp(nvp)
      real(dp), intent(in) :: b_ov_s(nos*nvs, naux), b_vv_s(nvs*nvs, naux), t1s(nos, nvs), eps_os(nos), eps_vs(nvs)
      real(dp), intent(in) :: ooov_ps(nop, nop, nos, nvs)   !! (jm|IA): pair oo, single ov
      real(dp), intent(in) :: ooov_sp(nos, nos, nop, nvp)   !! (IM|kc): single oo, pair ov
      real(dp), intent(in) :: t2ab(:, :, :, :), ovov_ab(:, :, :, :)
      logical, intent(in) :: swap
      real(dp), intent(out) :: et
      integer, intent(out) :: ierr

      real(dp), allocatable :: ovvv(:, :, :, :), ovvv_ps(:, :, :, :), ovvv_sp(:, :, :, :), t2m(:, :, :, :)
      real(dp), allocatable :: ovov_ps(:, :, :, :), w(:, :, :, :, :, :), v(:, :, :, :, :, :)
      integer :: ii, j, k, aa, b, c, e, m
      real(dp) :: s, r, d3

      et = 0.0_dp
      ! the two six-index arrays are what may not fit: their failure is a status, not an abort
      allocate (w(nos, nop, nop, nvs, nvp, nvp), stat=ierr)
      if (ierr == 0) allocate (v(nos, nop, nop, nvs, nvp, nvp), stat=ierr)
      if (ierr /= 0) return
      allocate (ovvv(nop, nvp, nvp, nvp), ovvv_ps(nop, nvp, nvs, nvs), ovvv_sp(nos, nvs, nvp, nvp), &
                t2m(nop, nos, nvp, nvs), ovov_ps(nop, nvp, nos, nvs))
      call fill_ovvv(nop, nvp, nvp, naux, b_ov_p, b_vv_p, ovvv)      ! (kc|eb)
      call fill_ovvv(nop, nvp, nvs, naux, b_ov_p, b_vv_s, ovvv_ps)   ! (kc|EA)
      call fill_ovvv(nos, nvs, nvp, naux, b_ov_s, b_vv_p, ovvv_sp)   ! (IA|ec)
      ! t2m(j,I,b,A): pair occupied, single occupied, pair virtual, single virtual; (kc|IA) likewise
      do aa = 1, nvs
         do b = 1, nvp
            do ii = 1, nos
               do j = 1, nop
                  if (swap) then
                     t2m(j, ii, b, aa) = t2ab(ii, j, aa, b)
                  else
                     t2m(j, ii, b, aa) = t2ab(j, ii, b, aa)
                  end if
               end do
            end do
         end do
      end do
      do aa = 1, nvs
         do ii = 1, nos
            do c = 1, nvp
               do k = 1, nop
                  if (swap) then
                     ovov_ps(k, c, ii, aa) = ovov_ab(ii, aa, k, c)
                  else
                     ovov_ps(k, c, ii, aa) = ovov_ab(k, c, ii, aa)
                  end if
               end do
            end do
         end do
      end do
      do c = 1, nvp
         do b = 1, nvp
            do aa = 1, nvs
               do k = 1, nop
                  do j = 1, nop
                     do ii = 1, nos
                        s = 0.0_dp
                        do e = 1, nvp
                           s = s + 2.0_dp*t2m(j, ii, e, aa)*ovvv(k, c, e, b) + t2pp(j, k, b, e)*ovvv_sp(ii, aa, e, c)
                        end do
                        do e = 1, nvs
                           s = s + 2.0_dp*t2m(j, ii, b, e)*ovvv_ps(k, c, e, aa)
                        end do
                        do m = 1, nop
                           ! (kc|jm) = ooov_p(j,m,k,c); (IA|km) = ooov_ps(k,m,I,A)
                           s = s - 2.0_dp*t2m(m, ii, b, aa)*ooov_p(j, m, k, c) - t2pp(j, m, b, c)*ooov_ps(k, m, ii, aa)
                        end do
                        do m = 1, nos
                           ! (kc|IM) = ooov_sp(I,M,k,c)
                           s = s - 2.0_dp*t2m(j, m, b, aa)*ooov_sp(ii, m, k, c)
                        end do
                        w(ii, j, k, aa, b, c) = s
                        v(ii, j, k, aa, b, c) = ovov_p(j, b, k, c)*t1s(ii, aa) + 2.0_dp*ovov_ps(k, c, ii, aa)*t1p(j, b)
                     end do
                  end do
               end do
            end do
         end do
      end do
      do c = 1, nvp
         do b = 1, nvp
            do aa = 1, nvs
               do k = 1, nop
                  do j = 1, nop
                     do ii = 1, nos
                        ! r = w - w(I,k,j); r += r(I,k,j,A,c,b)
                        r = w(ii, j, k, aa, b, c) - w(ii, k, j, aa, b, c) + w(ii, k, j, aa, c, b) - w(ii, j, k, aa, c, b)
                        d3 = eps_os(ii) + eps_op(j) + eps_op(k) - eps_vs(aa) - eps_vp(b) - eps_vp(c)
                        et = et + (w(ii, j, k, aa, b, c) + v(ii, j, k, aa, b, c))*r/d3
                     end do
                  end do
               end do
            end do
         end do
      end do
   end subroutine ref_mixed

   pure function uccsd_triples_triple_bytes(noa, nva, nob, nvb) result(bytes)
      !! Bytes of one occupied triple in the tile budget of the GEMM routine (uccsd_triples_dev_triple_bytes, the
      !! routine's own figure per spin case), the largest over the cases that run (three active occupied orbitals of
      !! a spin; two of the pair spin and one of the other); 0 when none runs. An explicit budget below it refuses the
      !! (T): trc_run_rccsd warns of that before the iterations, and check_uccsd_run checks this figure against the
      !! routine's own refusal.
      integer, intent(in) :: noa, nva, nob, nvb
      integer(int64) :: bytes

      bytes = 0_int64
      if (noa >= 3) bytes = max(bytes, uccsd_triples_dev_triple_bytes(UCCSD_T_AAA, nva, nvb))
      if (nob >= 3) bytes = max(bytes, uccsd_triples_dev_triple_bytes(UCCSD_T_BBB, nva, nvb))
      if (noa >= 2 .and. nob >= 1) bytes = max(bytes, uccsd_triples_dev_triple_bytes(UCCSD_T_AAB, nva, nvb))
      if (nob >= 2 .and. noa >= 1) bytes = max(bytes, uccsd_triples_dev_triple_bytes(UCCSD_T_ABB, nva, nvb))
   end function uccsd_triples_triple_bytes

end module trc_uccsd_triples
