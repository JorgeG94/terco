module trc_rccsd_grad_fitted
   !!
   !! The fitted side of the closed-shell RI-CCSD nuclear gradient: what needs the three-index two-particle density
   !! g3(pq,P) = sum_rs Gamma(pqrs) b(rs,P) of trc_rccsd_density and the auxiliary integrals. The SCF side (the
   !! Z-vector, the relaxed and energy-weighted densities, the four-centre and one-electron derivatives) is
   !! trc_rimp2_grad's, shared; trc_rccsd_grad assembles.
   !!
   !! With J = (P|Q) = L L^T and b = (pq|Q) L^-T, the factors the CCSD was built from (trc_rccsd_ints), and p, q, r, s
   !! active orbitals, t any orbital, mu nu the Cartesian AOs, Q the auxiliary functions:
   !!
   !!     gamma3(pq,Q) = sum_P g3(pq,P) (L^-1)_PQ                      the density of the raw (pq|Q)
   !!     gamma2(P,Q)  = [L^-T (sum_pq g3(pq,.) b(pq,.)) L^-1]_PQ      symmetric: Gamma(pqrs) = Gamma(rspq)
   !!     G(nu,p,Q)    = sum_q C(nu,q) gamma3(qp,Q)
   !!     Y(t,p)       = sum_(mu nu Q) C(mu,t) (mu nu|Q) G(nu,p,Q)     = sum_(q P) b(tq,P) g3(pq,P)
   !!     dE2/dR       = sum_(mu nu Q) gamma3_ao(mu nu,Q) d(mu nu|Q)/dR - 1/2 sum_PQ gamma2 d(P|Q)/dR
   !!
   !! with gamma3_ao(mu nu,Q) = sum_p C(mu,p) G(nu,p,Q). Y is the two-electron part of the orbital Lagrangian, over
   !! EVERY orbital t, the frozen ones included: it comes from the raw integrals, so no b(tq,P) of a frozen t is
   !! needed (trc_rccsd_ints holds active orbitals only). Nothing larger than (nact^2, naux) and the
   !! (nao, nao, block) integrals is formed: no o v^3 and no v^4 array.
   !!
   !! L is rebuilt here with the calls that built it for the CCSD (rimp2_relax_metric_factor: the same metric
   !! integrals, spherical fold and Cholesky). The caller checks the convention at run time: sum_p Y(p,p) is the
   !! two-electron part of the energy only if g3 and L agree (trc_rccsd_grad, the energy check).
   !!
   !! MEMORY (device, doubles; x auxiliary functions, xc Cartesian ones, n Cartesian AOs, m = o + v). Held
   !! beside the densities: 3 x^2 and xc^2 (the metric and gamma2), the 2 n m of the half-transformed Lagrangian and
   !! the (o^2 + o v + v^2) xc of gamma3 over the Cartesian auxiliary functions (the densities are released once it
   !! exists). Per Cartesian auxiliary function of a block: 2 n^2 + 2 n m + n max(o, v). The block is what fits the
   !! free memory, or `aux_block`.
   !!
   !! One rank. A refusal is returned in `message`; nothing is left mapped.
   use pic_types, only: dp, int64
   use pic_timer, only: timer_type
   use pic_strings, only: to_string
   use trc_basis_types, only: trc_basis_t, trc_pairlist_t
   use trc_cart, only: ncart => cart_ncart_of
   use trc_integrals, only: trc_df_3c
   use trc_df_grad_kernels, only: df_grad_2c_driver, df_grad_3c_driver, df_grad_3c_plan, DFG_NPCLS
   use trc_rys_select, only: rys_select_tables_init
   use trc_linalg, only: trc_linalg_t, trc_gemm_batch_t, trc_gemm_batch
   use trc_sph, only: sph_cols_sph_to_cart
   use trc_error, only: error_t
   use trc_device_memory, only: device_memory_free_bytes, device_memory_fits
   use trc_rccsd_ints, only: trc_rccsd_ints_t
   use trc_rccsd_density, only: trc_rccsd_density_t
   use trc_rimp2_relax, only: rimp2_relax_metric_factor, rimp2_relax_z_to_cart, rimp2_relax_next_aux_block, &
                              rimp2_relax_reorder_last_two, rimp2_relax_zero_vector
   implicit none
   private

   public :: trc_rccsd_grad_fitted_t, rccsd_grad_fitted_terms

   integer(int64), parameter :: RESERVE_BYTES = 512_int64*1024*1024
   !! device memory left free for cuBLAS and the derivative kernels' own arrays, as trc_rimp2_relax keeps

   type :: trc_rccsd_grad_fitted_t
      !! What the fitted side returns (host) and how it was asked to run
      integer :: aux_block = 0
      !! Cartesian auxiliary functions per (mu nu|Q) block; 0 takes what fits the free memory
      integer :: block_used = 0  !! the largest block of the last call, Cartesian auxiliary functions
      real(dp), allocatable :: lagrangian(:, :)  !! Y(t,p): (nmo, nact), p occupied then virtual
      real(dp), allocatable :: grad(:, :)        !! (3, natm): the three- and two-centre derivative terms
      character(len=300) :: message = ""         !! empty on success
      real(dp) :: seconds(2) = 0.0_dp
      !! device seconds: the metric with the two-centre term; the three-index pass
   end type trc_rccsd_grad_fitted_t

   type :: work_t
      !! The dimensions of one call and its device-resident arrays, passed whole to the private steps as
      !! trc_rimp2_relax's relax_work_t is: each component is mapped on its own, never the object.
      integer :: n = 0, nmo = 0, no = 0, nv = 0, nact = 0, naux = 0, naux_c = 0, natm = 0
      integer :: block_size = 0  !! Cartesian auxiliary functions per block
      real(dp), allocatable :: oo(:, :), ov(:, :), vv(:, :)  !! gamma3 (pair, Cartesian auxiliary function)
      real(dp), allocatable :: grad(:, :)                    !! (3, natm)
   end type work_t

contains

   subroutine rccsd_grad_fitted_terms(b, aux, pl, la, ints, ccart, den, out)
      !! Fills `out` (the module header) from the densities `den`, which are consumed: they are released as soon as
      !! their last use is past, or on a refusal. `ccart` (nao, nmo) are the orbitals in the Cartesian AO space,
      !! occupied first, device-resident; the nocc - ints%no lowest are frozen. `b`, `aux`, `pl` and the factors of
      !! `ints` device-resident.
      type(trc_basis_t), intent(in) :: b, aux
      type(trc_pairlist_t), intent(in) :: pl
      type(trc_linalg_t), intent(inout) :: la
      type(trc_rccsd_ints_t), intent(in) :: ints
      real(dp), intent(in), contiguous :: ccart(:, :)
      type(trc_rccsd_density_t), intent(inout) :: den
      type(trc_rccsd_grad_fitted_t), intent(inout) :: out

      type(work_t) :: w
      type(error_t) :: status
      type(timer_type) :: tc
      real(dp), allocatable :: jm(:, :)
      integer(int64) :: held

      out%message = ""
      out%seconds = 0.0_dp
      out%block_used = 0
      if (allocated(out%lagrangian)) deallocate (out%lagrangian)
      if (allocated(out%grad)) deallocate (out%grad)
      w%n = b%nao
      w%nmo = size(ccart, 2)
      w%no = ints%no
      w%nv = ints%nv
      w%nact = w%no + w%nv
      w%naux = ints%naux
      w%naux_c = aux%nao
      w%natm = b%natm

      ! Everything held through the call, then the block from what is left, before anything is allocated.
      held = 8_int64*(3_int64*int(w%naux, int64)**2 + int(w%naux_c, int64)**2 + &
                      2_int64*int(w%n, int64)*int(w%nact, int64) + int(w%naux_c, int64)*pair_rows(w))
      if (aux%spherical) held = held + 16_int64*int(w%naux, int64)*int(w%naux_c, int64)
      call choose_block(w, aux, out%aux_block, held, status)
      if (status%has_error()) then
         out%message = status%get_message()
         call den%release()
         return
      end if
      call rys_select_tables_init()

      call la%sync()
      call tc%start()
      allocate (jm(w%naux, w%naux), w%grad(3, w%natm))
      !$acc enter data create(jm, w%grad)
      call rimp2_relax_zero_vector(3_int64*int(w%natm, int64), w%grad)
      call rimp2_relax_metric_factor(aux, la, w%naux, w%naux_c, jm)
      ! gamma2 and the two-centre derivative
      call two_centre_term(w, aux, la, ints, den, jm)
      ! gamma3 = g3 L^-1 in place, then over the Cartesian auxiliary functions
      call la%trsm("R", "L", "N", w%no*w%no, w%naux, 1.0_dp, jm, w%naux, den%g3_oo, w%no*w%no)
      call la%trsm("R", "L", "N", w%no*w%nv, w%naux, 1.0_dp, jm, w%naux, den%g3_ov, w%no*w%nv)
      call la%trsm("R", "L", "N", w%nv*w%nv, w%naux, 1.0_dp, jm, w%naux, den%g3_vv, w%nv*w%nv)
      !$acc exit data delete(jm)
      deallocate (jm)
      allocate (w%oo(w%no*w%no, w%naux_c), w%ov(w%no*w%nv, w%naux_c), w%vv(w%nv*w%nv, w%naux_c))
      !$acc enter data create(w%oo, w%ov, w%vv)
      call to_cartesian_aux(aux, w%no*w%no, w%naux, w%naux_c, den%g3_oo, w%oo)
      call to_cartesian_aux(aux, w%no*w%nv, w%naux, w%naux_c, den%g3_ov, w%ov)
      call to_cartesian_aux(aux, w%nv*w%nv, w%naux, w%naux_c, den%g3_vv, w%vv)
      call den%release()
      call la%sync()
      out%seconds(1) = tc%get_elapsed_time()

      ! the Lagrangian and the three-centre derivative
      call tc%start()
      allocate (out%lagrangian(w%nmo, w%nact))
      !$acc enter data create(out%lagrangian)
      call three_centre_pass(w, b, aux, pl, la, ccart, out)
      !$acc update self(out%lagrangian, w%grad)
      !$acc exit data delete(out%lagrangian)
      allocate (out%grad(3, w%natm))
      out%grad = w%grad
      !$acc exit data delete(w%grad, w%oo, w%ov, w%vv)
      deallocate (w%grad, w%oo, w%ov, w%vv)
      call la%sync()
      out%seconds(2) = tc%get_elapsed_time()
   end subroutine rccsd_grad_fitted_terms

   subroutine to_cartesian_aux(aux, nrow, naux, naux_c, x, y)
      !! y := x with its auxiliary columns on the Cartesian functions the derivative kernels run over: expanded for a
      !! spherical `aux` (trc_sph), copied otherwise. Device-resident.
      type(trc_basis_t), intent(in) :: aux
      integer, intent(in) :: nrow, naux, naux_c
      real(dp), intent(in) :: x(nrow, naux)
      real(dp), intent(inout) :: y(nrow, naux_c)
      integer(int64) :: t

      if (aux%spherical) then
         call sph_cols_sph_to_cart(aux, nrow, x, y)
         return
      end if
      do concurrent(t=0:int(nrow, int64)*int(naux_c, int64) - 1)
         y(int(mod(t, int(nrow, int64))) + 1, int(t/nrow) + 1) = x(int(mod(t, int(nrow, int64))) + 1, int(t/nrow) + 1)
      end do
   end subroutine to_cartesian_aux

   pure function pair_rows(w) result(rows)
      !! The rows of gamma3's three blocks together
      type(work_t), intent(in) :: w
      integer(int64) :: rows

      rows = int(w%no, int64)**2 + int(w%no, int64)*int(w%nv, int64) + int(w%nv, int64)**2
   end function pair_rows

   subroutine choose_block(w, aux, requested, held, status)
      !! w%block_size := the Cartesian auxiliary functions per block: `requested` when positive, else as many as fit
      !! the free memory beside `held` (all of them when the memory is unknown). Refused in `status` when the held
      !! arrays and that block do not fit.
      type(work_t), intent(inout) :: w
      type(trc_basis_t), intent(in) :: aux
      integer, intent(in) :: requested
      integer(int64), intent(in) :: held
      type(error_t), intent(inout) :: status

      integer(int64) :: per, free, room
      integer :: ish, widest
      logical :: fits

      widest = 1
      do ish = 1, aux%nshell
         widest = max(widest, ncart(aux%sh_l(ish)))
      end do
      per = 8_int64*(2_int64*int(w%n, int64)**2 + 2_int64*int(w%n, int64)*int(w%nact, int64) + &
                     int(w%n, int64)*int(max(w%no, w%nv), int64))
      w%block_size = w%naux_c
      free = device_memory_free_bytes()
      if (requested > 0) then
         w%block_size = min(max(requested, widest), w%naux_c)
      else if (free >= 0) then
         room = free - held - min(RESERVE_BYTES, free/8)
         w%block_size = int(max(int(widest, int64), min(int(w%naux_c, int64), room/per)))
      end if
      fits = device_memory_fits(status, "the three-index gradient terms (nao "//to_string(w%n)// &
                                ", o "//to_string(w%no)//", v "//to_string(w%nv)//", "//to_string(w%naux)// &
                                " auxiliary functions, blocks of "//to_string(w%block_size)//")", &
                                held + per*int(w%block_size, int64))
      if (.not. fits) w%block_size = 0
   end subroutine choose_block

   subroutine two_centre_term(w, aux, la, ints, den, jm)
      !! w%grad += sum_PQ Z(P,Q) d(P|Q)/dR with Z = -gamma2/2 (symmetrised), gamma2 = L^-T (g3^T b) L^-1; the
      !! orbital pairs ov and vo are one block counted twice
      type(work_t), intent(inout) :: w
      type(trc_basis_t), intent(in) :: aux
      type(trc_linalg_t), intent(inout) :: la
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_density_t), intent(in) :: den
      real(dp), intent(in) :: jm(w%naux, w%naux)

      real(dp), allocatable :: g2(:, :), z(:, :), zcart(:, :)
      integer :: x, oo, ov, vv

      x = w%naux
      oo = w%no*w%no
      ov = w%no*w%nv
      vv = w%nv*w%nv
      allocate (g2(x, x), z(x, x), zcart(w%naux_c, w%naux_c))
      !$acc enter data create(g2, z, zcart)
      call la%gemm("T", "N", x, x, oo, 1.0_dp, den%g3_oo, oo, ints%b_oo, oo, 0.0_dp, g2, x)
      call la%gemm("T", "N", x, x, ov, 2.0_dp, den%g3_ov, ov, ints%b_ov, ov, 1.0_dp, g2, x)
      call la%gemm("T", "N", x, x, vv, 1.0_dp, den%g3_vv, vv, ints%b_vv, vv, 1.0_dp, g2, x)
      call la%trsm("L", "L", "T", x, x, 1.0_dp, jm, x, g2, x)
      call la%trsm("R", "L", "N", x, x, 1.0_dp, jm, x, g2, x)
      call scaled_symmetric_part(x, -0.25_dp, g2, z)
      call rimp2_relax_z_to_cart(aux, la, x, w%naux_c, z, zcart)
      call df_grad_2c_driver(aux%nshell, w%naux_c, aux%maxnp, aux%sh_l, aux%sh_np, aux%sh_ao, aux%sh_at, &
                             aux%sh_e, aux%sh_c, aux%sh_r, w%natm, zcart, w%grad)
      !$acc exit data delete(g2, z, zcart)
      deallocate (g2, z, zcart)
   end subroutine two_centre_term

   subroutine three_centre_pass(w, b, aux, pl, la, ccart, out)
      !! out%lagrangian (device) := Y and w%grad += the three-centre derivative, from gamma3 over the Cartesian
      !! auxiliary functions and (mu nu|Q) rebuilt a block of auxiliary shells at a time
      type(work_t), intent(inout) :: w
      type(trc_basis_t), intent(in) :: b, aux
      type(trc_pairlist_t), intent(in) :: pl
      type(trc_linalg_t), intent(inout) :: la
      real(dp), intent(in) :: ccart(w%n, w%nmo)
      type(trc_rccsd_grad_fitted_t), intent(inout) :: out

      type(trc_basis_t) :: aux_subset
      real(dp), allocatable :: tens(:, :, :), go(:, :, :), gv(:, :, :), gp(:, :), mm(:, :, :)
      real(dp), allocatable :: ro(:, :), rv(:, :), cq0(:), pd(:, :)
      integer, allocatable :: q_a(:), q_b(:), q_o(:), q_n(:)
      integer :: coff(0:DFG_NPCLS)
      integer :: n, no, nv, s0, s1, p0, np, first

      n = w%n
      no = w%no
      nv = w%nv
      first = w%nmo - w%nact + 1  ! the lowest correlated orbital
      allocate (ro(n, no), rv(n, nv), cq0(w%naux_c))
      !$acc enter data create(ro, rv, cq0)
      call rimp2_relax_zero_vector(int(n, int64)*int(no, int64), ro)
      call rimp2_relax_zero_vector(int(n, int64)*int(nv, int64), rv)
      call rimp2_relax_zero_vector(int(w%naux_c, int64), cq0)
      call df_grad_3c_plan(b%nshell, b%maxnp, b%sh_l, b%sh_np, b%sh_e, b%sh_c, b%sh_r, pl%npair, pl%p_i, &
                           pl%p_j, coff, q_a, q_b, q_o, q_n, pd)
      !$acc enter data copyin(q_a, q_b, q_o, q_n, pd)

      s0 = 1
      do while (s0 <= aux%nshell)
         call rimp2_relax_next_aux_block(aux, s0, w%block_size, s1, p0, np)
         out%block_used = max(out%block_used, np)
         call aux%subset(s0, s1, aux_subset)
         call aux_subset%to_device()
         allocate (tens(n, n, np), go(n, no, np), gv(n, nv, np), gp(n*np, max(no, nv)), mm(n, n, np))
         !$acc enter data create(tens, go, gv, gp, mm)
         call trc_df_3c(b, pl, aux_subset, tens)
         call half_densities(w, la, ccart(1, first), p0, np, go, gv)
         ! R(mu,p) += sum_(nu Q) (mu nu|Q) G(nu,p,Q), G reordered to (nu, Q, p)
         call rimp2_relax_reorder_last_two(n, no, np, go, gp)
         call la%gemm("N", "N", n, no, n*np, 1.0_dp, tens, n, gp, n*np, 1.0_dp, ro, n)
         call rimp2_relax_reorder_last_two(n, nv, np, gv, gp)
         call la%gemm("N", "N", n, nv, n*np, 1.0_dp, tens, n, gp, n*np, 1.0_dp, rv, n)
         call half_of_ao_density(w, la, ccart(1, first), np, go, gv, mm)
         ! grad += sum (M + M^T)(mu,nu,Q) d(mu nu|Q)/dR = gamma3_ao . d(mu nu|Q). jc = 0: the kernels' own J part
         ! reads `cq0` (zeros) and `mm` as its density and contributes nothing.
         call df_grad_3c_driver(b%nshell, n, b%sh_ao, b%sh_at, b%sh_r, coff, pl%npair, q_a, q_b, q_o, q_n, &
                                size(pd, 2), pd, aux_subset%nshell, aux_subset%maxnp, aux_subset%sh_l, &
                                aux_subset%sh_np, aux_subset%sh_ao, aux_subset%sh_at, aux_subset%sh_e, &
                                aux_subset%sh_c, aux_subset%sh_r, w%natm, 2, n, np, mm, 0.0_dp, w%naux_c, 0, cq0, &
                                mm, w%grad)
         !$acc exit data delete(tens, go, gv, gp, mm)
         deallocate (tens, go, gv, gp, mm)
         call aux_subset%release()
         s0 = s1 + 1
      end do
      ! Y(t,p) = sum_mu C(mu,t) R(mu,p)
      call la%gemm("T", "N", w%nmo, no, n, 1.0_dp, ccart, n, ro, n, 0.0_dp, out%lagrangian, w%nmo)
      call la%gemm("T", "N", w%nmo, nv, n, 1.0_dp, ccart, n, rv, n, 0.0_dp, out%lagrangian(1, no + 1), w%nmo)
      !$acc exit data delete(q_a, q_b, q_o, q_n, pd, ro, rv, cq0)
      deallocate (q_a, q_b, q_o, q_n, pd, ro, rv, cq0)
   end subroutine three_centre_pass

   subroutine half_densities(w, la, cact, p0, np, go, gv)
      !! G(nu,p,Q) = sum_q C(nu,q) gamma3(qp,Q) for the `np` auxiliary functions from `p0`: `go` for the occupied p,
      !! `gv` for the virtual p. gamma3_vo(a,i) is gamma3_ov(i,a), hence the transposed operand of the second GEMM.
      type(work_t), intent(in) :: w
      type(trc_linalg_t), intent(inout) :: la
      real(dp), intent(in) :: cact(w%n, w%nact)
      integer, intent(in) :: p0, np
      real(dp), intent(inout) :: go(w%n, w%no, np), gv(w%n, w%nv, np)

      type(trc_gemm_batch_t) :: shape
      integer :: n, no, nv

      n = w%n
      no = w%no
      nv = w%nv
      call la%gemm("N", "N", n, no*np, no, 1.0_dp, cact, n, w%oo(1, p0), no, 0.0_dp, go, n)
      shape = trc_gemm_batch(n, no, nv, np, ldb=no, sa=0_int64, sb=int(no, int64)*nv, transb="T")
      call la%gemm_batched(shape, cact(1, no + 1), w%ov(1, p0), go, beta=1.0_dp)
      call la%gemm("N", "N", n, nv*np, no, 1.0_dp, cact, n, w%ov(1, p0), no, 0.0_dp, gv, n)
      call la%gemm("N", "N", n, nv*np, nv, 1.0_dp, cact(1, no + 1), n, w%vv(1, p0), nv, 1.0_dp, gv, n)
   end subroutine half_densities

   subroutine half_of_ao_density(w, la, cact, np, go, gv, mm)
      !! mm(mu,nu,Q) = gamma3_ao(mu nu,Q)/2 = sum_p C(mu,p) G(nu,p,Q)/2, p occupied and virtual: the derivative
      !! kernels contract mm + mm^T
      type(work_t), intent(in) :: w
      type(trc_linalg_t), intent(inout) :: la
      real(dp), intent(in) :: cact(w%n, w%nact)
      integer, intent(in) :: np
      real(dp), intent(in) :: go(w%n, w%no, np), gv(w%n, w%nv, np)
      real(dp), intent(inout) :: mm(w%n, w%n, np)

      type(trc_gemm_batch_t) :: shape

      shape = trc_gemm_batch(w%n, w%n, w%no, np, sa=0_int64, transb="T")
      call la%gemm_batched(shape, cact, go, mm, alpha=0.5_dp)
      shape = trc_gemm_batch(w%n, w%n, w%nv, np, sa=0_int64, transb="T")
      call la%gemm_batched(shape, cact(1, w%no + 1), gv, mm, alpha=0.5_dp, beta=1.0_dp)
   end subroutine half_of_ao_density

   subroutine scaled_symmetric_part(n, alpha, x, y)
      !! y := alpha (x + x^T), (n, n), on the device
      integer, intent(in) :: n
      real(dp), intent(in) :: alpha
      real(dp), intent(in) :: x(n, n)
      real(dp), intent(inout) :: y(n, n)
      integer :: t, i, j

      do concurrent(t=0:n*n - 1) local(i, j)
         i = mod(t, n) + 1
         j = t/n + 1
         y(i, j) = alpha*(x(i, j) + x(j, i))
      end do
   end subroutine scaled_symmetric_part

end module trc_rccsd_grad_fitted
