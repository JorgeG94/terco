module trc_rccsd_triples_response
   !!
   !! The (T) response of closed-shell RI-CCSD(T): the HOST REFERENCE of the reverse-mode derivative of the occupied-driven
   !! (T) energy (trc_rccsd_triples_ijk), in plain loops and host BLAS, for small systems.
   !!
   !! From the converged (or any fixed) t1(i,a), t2(i,j,a,b), the three-index factors b_oo, b_ov, b_vv of
   !! `trc_rccsd_ints_t` and the canonical orbital energies, one pass over the occupied triples i >= j >= k returns
   !!
   !!     e_t                          E(T), the same number as `rccsd_triples_reference`
   !!     t1bar, t2bar                 dE(T)/dt1, dE(T)/dt2 (t2bar symmetric under (ia) <-> (jb))
   !!     b_oo_bar, b_ov_bar, b_vv_bar dE(T)/db of the three-index factors (the oo and vv ones symmetric in the pair)
   !!     l1_source, l2_source         what the CCSD Lambda equations receive from (T), in pyscf's normalisation
   !!     g3_oo, g3_ov, g3_vv          the (T) increment of g3(pq,P), the density contracted with the factors
   !!     gamma_oo, gamma_vv           the (T) one-particle density, the FULL oo and vv blocks, off-diagonals included
   !!
   !! with the arrays in the layouts of the integrals: b_oo(ij,P), b_ov(ia,P), b_vv(ab,P), the first orbital fastest.
   !!
   !! THE ENERGY AS IT IS DIFFERENTIATED. For an occupied triple (i,j,k), i >= j >= k, not all equal, with m the number
   !! of its distinct permutations (6, 3), c = m/3:
   !!
   !!     A'_o(x,y,K) = [ (o x|f y) | t2(m,o,y,x) ]    K = f (1..nv), then K = nv + m;  built from b_ov, b_vv per orbital
   !!     B'_{o2 o3}(K,w) = [ t2(o3,o2,w,f) ; -(o2 m|o3 w) ]
   !!     U1(p,q,r) = A'_i(p,q,:) B'_jk(:,r) + A'_j(q,p,:) B'_ik(:,r)
   !!     U2(p,q,r) = A'_i(p,q,:) B'_kj(:,r) + A'_k(q,p,:) B'_ij(:,r)
   !!     U3(p,q,r) = A'_j(p,q,:) B'_ki(:,r) + A'_k(q,p,:) B'_ji(:,r)
   !!     W(abc) = U1(a,b,c) + U2(a,c,b) + U3(b,c,a),   V(abc) = (ia|jb) t1(kc) + (ia|kc) t1(jb) + (jb|kc) t1(ia)
   !!     D = e_i + e_j + e_k - e_a - e_b - e_c,   R f(abc) = 4 f(abc) + f(bca) + f(cab) - 2 f(cba) - 2 f(acb) - 2 f(bac)
   !!     E(T) = sum_triples c sum_abc (W + V) R(W) / D
   !!
   !! R is self-adjoint and commutes with D, so dE/dW = c R(2W + V)/D and dE/dV = c R(W)/D. Each product of U is
   !! reversed with two GEMMs (the adjoints of A' and of B'). The A' adjoint of an orbital is contracted at once with
   !! the factors and dropped (b_ov_bar, b_vv_bar, and its t2 columns into t2bar), so nothing of shape (o,v,v,v) is ever
   !! held: this reference rebuilds the (at most three) slices of every triple instead of caching them, and its largest
   !! arrays are the per-triple 3 v^3 frames, B' (o^2 v (v+o)) and the o^2 v^2 and o^3 v blocks of ovov and ooov.
   !! These two are rebuilt from the factors, so the adjoints are the derivatives with respect to the factors; the
   !! integral blocks a caller holds besides the factors are not read.
   !!
   !! THE OFF-DIAGONAL DENSITY. E(T) with the denominator written through the full Fock blocks is invariant to rotations
   !! of the active occupied and of the virtual orbitals, so the pair element follows from the adjoints already held:
   !!
   !!     A_occ(p,q) = t1bar(p,:).t1(q,:) + 2 t2bar(p,...).t2(q,...) + 2 b_oo_bar(p,..).b_oo(q,..) + b_ov_bar(p,..).b_ov(q,..)
   !!     gamma(p,q) = [A(p,q) - A(q,p)] / (2 (e_p - e_q))                   (and the same over the virtual index)
   !!
   !! which is undefined at a gap of zero and inaccurate at a small one. A pair whose gap is below
   !! `direct_threshold` (or every pair, with `all_direct`: the check mode) takes its element from the numerator form
   !! gamma_ab = sum (W+V)/D(a..) R(W)/D(b..) instead: for virtual pairs three dot products of length v^2 per triple, for
   !! occupied pairs a second pass over the triples (p,l,m) and (q,l,m), l >= m. The two forms agree wherever both apply.
   !! `direct_threshold` is at least `RCCSD_TRIPLES_RESPONSE_MIN_GAP`, so that no pair is divided by a gap of round-off
   !! size: a degenerate pair of a converged SCF is split by 1e-16 to 1e-15.
   !!
   !! Not here: the device pass, the slice cache, tiles, ranks, the Lambda equations and the gradient driver.
   !! HOST ONLY: nothing is a `do concurrent`, the BLAS is the host BLAS through pic_gemm.
   use pic_types, only: dp, int_index
   use pic_blas_interfaces, only: pic_gemm
   use pic_sorting, only: sort_index
   use pic_strings, only: to_string
   use trc_error, only: error_t, ERROR_VALIDATION
   use trc_rccsd_ints, only: trc_rccsd_ints_t
   use trc_rccsd_inter, only: trc_rccsd_amps_t
   implicit none
   private

   public :: trc_rccsd_triples_response_options_t, trc_rccsd_triples_response_t
   public :: rccsd_triples_response_run, RCCSD_TRIPLES_RESPONSE_DIRECT_GAP, RCCSD_TRIPLES_RESPONSE_MIN_GAP
   public :: rccsd_triples_response_finite, rccsd_triples_response_clear

   real(dp), parameter :: RCCSD_TRIPLES_RESPONSE_DIRECT_GAP = 1.0e-5_dp
   !! the default gap below which an off-diagonal density element is computed from the numerator form
   real(dp), parameter :: RCCSD_TRIPLES_RESPONSE_MIN_GAP = 1.0e-8_dp
   !! the smallest `direct_threshold` accepted: the invariance form divides the round-off of its numerator (about 1e-18
   !! on elements of 1e-2) by twice the gap, so this keeps its error below about 1e-10

   integer, parameter :: N_PRODUCTS = 6
   !! the products A' B' that make the three frames U1, U2, U3 of a triple (i, j, k), two per frame
   integer, parameter :: WHICH_SLICE(N_PRODUCTS) = [1, 2, 1, 3, 2, 3]
   !! which of the orbitals (i, j, k) the slice A' of each product belongs to
   logical, parameter :: SWAPPED(N_PRODUCTS) = [.false., .true., .false., .true., .false., .true.]
   !! whether its first two indices are exchanged (A2')
   integer, parameter :: B_LEFT(N_PRODUCTS) = [2, 1, 3, 1, 3, 2]
   !! the first orbital (i, j, k position) of B'_{left right} of each product
   integer, parameter :: B_RIGHT(N_PRODUCTS) = [3, 3, 2, 2, 1, 1]
   !! the second orbital of B'
   integer, parameter :: FRAME_OF(N_PRODUCTS) = [1, 1, 2, 2, 3, 3]
   !! the frame each product adds to

   type :: trc_rccsd_triples_response_options_t
      !! Plain values only
      real(dp) :: direct_threshold = RCCSD_TRIPLES_RESPONSE_DIRECT_GAP
      !! an off-diagonal element with |e_p - e_q| below this comes from the numerator form; at least
      !! `RCCSD_TRIPLES_RESPONSE_MIN_GAP`
      logical :: all_direct = .false.
      !! every off-diagonal element from the numerator form (the check mode); the invariance form is then only compared
   end type trc_rccsd_triples_response_options_t

   type :: trc_rccsd_triples_response_t
      !! The result of `rccsd_triples_response_run`; shapes in the module header, nothing is set when the run refuses
      integer :: no = 0
      integer :: nv = 0
      integer :: naux = 0
      real(dp) :: e_t = 0.0_dp                    !! E(T) in Hartree
      real(dp), allocatable :: t1bar(:, :)        !! dE/dt1(i,a)
      real(dp), allocatable :: t2bar(:, :, :, :)  !! dE/dt2(i,j,a,b), symmetrised
      real(dp), allocatable :: b_oo_bar(:, :)     !! dE/db_oo(ij,P), symmetrised in (ij)
      real(dp), allocatable :: b_ov_bar(:, :)     !! dE/db_ov(ia,P)
      real(dp), allocatable :: b_vv_bar(:, :)     !! dE/db_vv(ab,P), symmetrised in (ab)
      real(dp), allocatable :: l1_source(:, :)    !! l1(i,a) += t1bar / (2 (e_i - e_a)) in every Lambda update
      real(dp), allocatable :: l2_source(:, :, :, :)
      !! l2(i,j,a,b) += (2 t2bar(i,j,a,b) + t2bar(j,i,a,b)) / (3 (e_i + e_j - e_a - e_b))
      real(dp), allocatable :: g3_oo(:, :)        !! the (T) increment of g3 over (ij,P): b_oo_bar
      real(dp), allocatable :: g3_ov(:, :)        !! over (ia,P): b_ov_bar / 2
      real(dp), allocatable :: g3_vv(:, :)        !! over (ab,P): b_vv_bar
      real(dp), allocatable :: gamma_oo(:, :)     !! the (T) one-particle density, active occupied block
      real(dp), allocatable :: gamma_vv(:, :)     !! virtual block
      integer :: n_direct_oo = 0                  !! occupied pairs (p > q) whose element came from the numerator form
      integer :: n_direct_vv = 0                  !! the same for virtual pairs
      real(dp) :: direct_vs_invariance = 0.0_dp
      !! largest |numerator form - invariance form| over the pairs with a gap of at least `direct_threshold` that were
      !! computed both ways (`all_direct`); 0 when none was
   end type trc_rccsd_triples_response_t

   type :: response_work_t
      !! Everything one run keeps besides the result: integrals rebuilt from the factors, B' and its adjoint, the
      !! slices of the triple in hand and their adjoints, the three frames
      integer :: no = 0
      integer :: nv = 0
      integer :: nk = 0                              !! v + o, the columns of A' and the rows of B'
      real(dp), allocatable :: ovov(:, :, :, :)      !! (ia|jb)
      real(dp), allocatable :: ooov(:, :, :, :)      !! (jm|ia)
      real(dp), allocatable :: tvb(:, :, :, :)       !! B'(K,w,o2,o3)
      real(dp), allocatable :: tvbbar(:, :, :, :)    !! its adjoint
      real(dp), allocatable :: ovovbar(:, :, :, :)   !! dE/d(ia|jb)
      real(dp), allocatable :: a(:, :, :)            !! A'(xy,K,slot), xy = x + v (y-1)
      real(dp), allocatable :: abar(:, :, :)         !! its adjoint
      real(dp), allocatable :: u(:, :, :)            !! U(xy,r,frame)
      real(dp), allocatable :: ubar(:, :, :)         !! its adjoint
      real(dp), allocatable :: dabar(:, :)           !! scratch (xy,K)
      integer :: orb(3) = 0                          !! the occupied orbital of each slot
      integer :: slot_of(3) = 0                      !! the slot of i, of j, of k
      integer :: nslot = 0                           !! slots in use (equal orbitals share one)
      integer, allocatable :: vpair(:, :)            !! the virtual pairs (a > b) taken from the numerator form
      real(dp), allocatable :: vdir(:)               !! their elements, accumulated over the triples
   end type response_work_t

contains

   subroutine rccsd_triples_response_run(ints, amps, resp, status, opts)
      !! E(T), its adjoints and the (T) density of the host copies of `ints` (b_oo, b_ov, b_vv, eps_o, eps_v) and `amps`;
      !! `status` says why not when the inputs are refused or a result is NaN or infinite, with `resp` then empty
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_triples_response_t), intent(out) :: resp
      type(error_t), intent(out) :: status
      type(trc_rccsd_triples_response_options_t), intent(in), optional :: opts

      type(trc_rccsd_triples_response_options_t) :: o
      type(response_work_t) :: wk
      character(len=:), allocatable :: why
      integer :: i, j, k

      if (present(opts)) o = opts
      why = refusal(ints, amps, o)
      if (len(why) > 0) then
         call status%set(ERROR_VALIDATION, "trc_rccsd_triples_response: "//why)
         return
      end if
      resp%no = ints%no
      resp%nv = ints%nv
      resp%naux = ints%naux
      call response_init(ints, resp, wk, o)
      call work_integrals(ints, amps, wk)
      do i = 1, ints%no
         do j = 1, i
            do k = 1, j
               if (i == j .and. j == k) cycle
               call load_slots(ints, amps, wk, [i, j, k])
               call forward_frames(wk, [i, j, k])
               call triple_response(ints, amps, resp, wk, [i, j, k])
               call reverse_frames(wk, [i, j, k])
               call flush_slots(ints, resp, wk)
            end do
         end do
      end do
      call finish_adjoints(ints, resp, wk)
      call offdiagonal(ints, amps, resp, wk, o)
      call outputs(ints, resp)
      if (.not. rccsd_triples_response_finite(resp)) then
         call rccsd_triples_response_clear(resp)
         call status%set(ERROR_VALIDATION, "trc_rccsd_triples_response: E(T), an adjoint or the density is NaN or "// &
                         "infinite (a zero denominator)")
      end if
   end subroutine rccsd_triples_response_run

   function rccsd_triples_response_finite(resp) result(yes)
      !! Whether E(T) and every array a caller reads are finite (a NaN fails the comparison too)
      type(trc_rccsd_triples_response_t), intent(in) :: resp
      logical :: yes

      yes = abs(resp%e_t) <= huge(1.0_dp)
      yes = yes .and. all(abs(resp%t1bar) <= huge(1.0_dp)) .and. all(abs(resp%t2bar) <= huge(1.0_dp))
      yes = yes .and. all(abs(resp%b_oo_bar) <= huge(1.0_dp)) .and. all(abs(resp%b_ov_bar) <= huge(1.0_dp)) &
            .and. all(abs(resp%b_vv_bar) <= huge(1.0_dp))
      yes = yes .and. all(abs(resp%l1_source) <= huge(1.0_dp)) .and. all(abs(resp%l2_source) <= huge(1.0_dp))
      yes = yes .and. all(abs(resp%gamma_oo) <= huge(1.0_dp)) .and. all(abs(resp%gamma_vv) <= huge(1.0_dp))
   end function rccsd_triples_response_finite

   subroutine rccsd_triples_response_clear(resp)
      !! `resp` as before a run: every array deallocated (intent(out) does it)
      type(trc_rccsd_triples_response_t), intent(out) :: resp

      resp%e_t = 0.0_dp
   end subroutine rccsd_triples_response_clear

   function refusal(ints, amps, o) result(why)
      !! Empty when the inputs can be used, else the reason
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_triples_response_options_t), intent(in) :: o
      character(len=:), allocatable :: why

      why = ""
      if (.not. allocated(ints%b_oo) .or. .not. allocated(ints%b_ov) .or. .not. allocated(ints%b_vv) .or. &
          .not. allocated(ints%eps_o) .or. .not. allocated(ints%eps_v)) then
         why = "the factors b_oo, b_ov, b_vv or the orbital energies are not allocated"
      else if (ints%no < 1 .or. ints%nv < 1) then
         why = "no occupied or no virtual orbitals: there are no triples"
      else if (.not. allocated(amps%t1) .or. .not. allocated(amps%t2)) then
         why = "the amplitudes are not allocated"
      else if (amps%no /= ints%no .or. amps%nv /= ints%nv) then
         why = "the amplitudes are of another size than the integrals"
      else if (any(shape(amps%t1) /= [ints%no, ints%nv]) .or. any(shape(amps%t2) /= [ints%no, ints%no, ints%nv, ints%nv])) then
         why = "the amplitude arrays do not have the shape (no, nv) and (no, no, nv, nv)"
      else if (any(shape(ints%b_oo) /= [ints%no*ints%no, ints%naux]) .or. &
               any(shape(ints%b_ov) /= [ints%no*ints%nv, ints%naux]) .or. &
               any(shape(ints%b_vv) /= [ints%nv*ints%nv, ints%naux]) .or. &
               size(ints%eps_o) /= ints%no .or. size(ints%eps_v) /= ints%nv) then
         why = "the factors or the orbital energies do not have the shapes of (no, nv, naux)"
      else if (.not. o%direct_threshold >= RCCSD_TRIPLES_RESPONSE_MIN_GAP) then
         why = "direct_threshold must be at least "//to_string(RCCSD_TRIPLES_RESPONSE_MIN_GAP, "es8.1")
      else if (.not. (all(abs(amps%t1) <= huge(1.0_dp)) .and. all(abs(amps%t2) <= huge(1.0_dp)) .and. &
                      all(abs(ints%b_oo) <= huge(1.0_dp)) .and. all(abs(ints%b_ov) <= huge(1.0_dp)) .and. &
                      all(abs(ints%b_vv) <= huge(1.0_dp)) .and. all(abs(ints%eps_o) <= huge(1.0_dp)) .and. &
                      all(abs(ints%eps_v) <= huge(1.0_dp)))) then
         ! checked here because with one occupied orbital there are no triples and E(T) = 0 hides a NaN
         why = "an amplitude, factor or orbital energy is NaN or infinite"
      end if
      if (len(why) > 0) why = trim(why)//" ("//to_string(ints%no)//" occupied, "//to_string(ints%nv)//" virtual)"
   end function refusal

   subroutine response_init(ints, resp, wk, o)
      !! Zeroed adjoints and densities, the work arrays, and the list of virtual pairs taken from the numerator form
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_triples_response_t), intent(inout) :: resp
      type(response_work_t), intent(inout) :: wk
      type(trc_rccsd_triples_response_options_t), intent(in) :: o

      integer :: no, nv, naux, a, b, n

      no = ints%no
      nv = ints%nv
      naux = ints%naux
      wk%no = no
      wk%nv = nv
      wk%nk = nv + no
      allocate (resp%t1bar(no, nv), resp%t2bar(no, no, nv, nv), resp%gamma_oo(no, no), resp%gamma_vv(nv, nv))
      allocate (resp%b_oo_bar(no*no, naux), resp%b_ov_bar(no*nv, naux), resp%b_vv_bar(nv*nv, naux))
      resp%t1bar = 0.0_dp
      resp%t2bar = 0.0_dp
      resp%gamma_oo = 0.0_dp
      resp%gamma_vv = 0.0_dp
      resp%b_oo_bar = 0.0_dp
      resp%b_ov_bar = 0.0_dp
      resp%b_vv_bar = 0.0_dp
      resp%e_t = 0.0_dp
      allocate (wk%tvb(wk%nk, nv, no, no), wk%tvbbar(wk%nk, nv, no, no), wk%ovovbar(no, nv, no, nv))
      allocate (wk%a(nv*nv, wk%nk, 3), wk%abar(nv*nv, wk%nk, 3), wk%dabar(nv*nv, wk%nk))
      allocate (wk%u(nv*nv, nv, 3), wk%ubar(nv*nv, nv, 3))
      wk%tvbbar = 0.0_dp
      wk%ovovbar = 0.0_dp
      n = 0
      do a = 1, nv
         do b = 1, a - 1
            if (o%all_direct .or. abs(ints%eps_v(a) - ints%eps_v(b)) < o%direct_threshold) n = n + 1
         end do
      end do
      allocate (wk%vpair(2, n), wk%vdir(n))
      wk%vdir = 0.0_dp
      n = 0
      do a = 1, nv
         do b = 1, a - 1
            if (o%all_direct .or. abs(ints%eps_v(a) - ints%eps_v(b)) < o%direct_threshold) then
               n = n + 1
               wk%vpair(:, n) = [a, b]
            end if
         end do
      end do
   end subroutine response_init

   subroutine work_integrals(ints, amps, wk)
      !! (ia|jb) and (jm|ia) from the factors, and B'(K,w,o2,o3) = [ t2(o3,o2,w,f) ; -(o2 m|o3 w) ]
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(response_work_t), intent(inout) :: wk

      real(dp), allocatable :: g(:, :)
      integer :: no, nv, o2, o3, w, f, m

      no = ints%no
      nv = ints%nv
      allocate (g(no*nv, no*nv))
      call pic_gemm(ints%b_ov, ints%b_ov, g, transb="T")
      wk%ovov = reshape(g, [no, nv, no, nv])
      deallocate (g)
      allocate (g(no*no, no*nv))
      call pic_gemm(ints%b_oo, ints%b_ov, g, transb="T")
      wk%ooov = reshape(g, [no, no, no, nv])
      do o3 = 1, no
         do o2 = 1, no
            do w = 1, nv
               do f = 1, nv
                  wk%tvb(f, w, o2, o3) = amps%t2(o3, o2, w, f)
               end do
               do m = 1, no
                  wk%tvb(nv + m, w, o2, o3) = -wk%ooov(o2, m, o3, w)
               end do
            end do
         end do
      end do
   end subroutine work_integrals

   subroutine load_slots(ints, amps, wk, ijk)
      !! The slices A' of the distinct orbitals of the triple (equal orbitals share one slot); their adjoints start at 0
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(response_work_t), intent(inout) :: wk
      integer, intent(in) :: ijk(3)

      integer :: n, s

      wk%nslot = 0
      do n = 1, 3
         wk%slot_of(n) = 0
         do s = 1, wk%nslot
            if (wk%orb(s) == ijk(n)) wk%slot_of(n) = s
         end do
         if (wk%slot_of(n) == 0) then
            wk%nslot = wk%nslot + 1
            wk%orb(wk%nslot) = ijk(n)
            wk%slot_of(n) = wk%nslot
            call build_slice(ints, amps, wk, ijk(n), wk%nslot)
         end if
      end do
      wk%abar(:, :, 1:wk%nslot) = 0.0_dp
   end subroutine load_slots

   subroutine build_slice(ints, amps, wk, o, slot)
      !! A'_o(x,y,K) = [ (o x|f y) | t2(m,o,y,x) ] with (o x|f y) = sum_P b_ov(o x,P) b_vv(f y,P): never (o,v,v,v)
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(response_work_t), intent(inout) :: wk
      integer, intent(in) :: o, slot

      real(dp), allocatable :: bo(:, :), c(:, :)
      integer :: no, nv, x, y, f, m

      no = wk%no
      nv = wk%nv
      allocate (bo(nv, ints%naux), c(nv, nv*nv))
      do x = 1, nv
         bo(x, :) = ints%b_ov(o + no*(x - 1), :)
      end do
      ! c(x, f + v (y-1)) = (o x|f y)
      call pic_gemm(bo, ints%b_vv, c, transb="T")
      do y = 1, nv
         do f = 1, nv
            do x = 1, nv
               wk%a(x + nv*(y - 1), f, slot) = c(x, f + nv*(y - 1))
            end do
         end do
         do m = 1, no
            do x = 1, nv
               wk%a(x + nv*(y - 1), nv + m, slot) = amps%t2(m, o, y, x)
            end do
         end do
      end do
   end subroutine build_slice

   function swap_xy(a, nv) result(b)
      !! b(x + v (y-1), K) = a(y + v (x-1), K): the slice with its first two indices exchanged
      real(dp), intent(in) :: a(:, :)
      integer, intent(in) :: nv
      real(dp) :: b(size(a, 1), size(a, 2))

      integer :: x, y

      do y = 1, nv
         do x = 1, nv
            b(x + nv*(y - 1), :) = a(y + nv*(x - 1), :)
         end do
      end do
   end function swap_xy

   subroutine forward_frames(wk, ijk)
      !! The three frames U1, U2, U3 of the triple: six products A' B'
      type(response_work_t), intent(inout) :: wk
      integer, intent(in) :: ijk(3)

      integer :: p, s

      wk%u = 0.0_dp
      do p = 1, N_PRODUCTS
         s = wk%slot_of(WHICH_SLICE(p))
         if (SWAPPED(p)) then
            call pic_gemm(swap_xy(wk%a(:, :, s), wk%nv), wk%tvb(:, :, ijk(B_LEFT(p)), ijk(B_RIGHT(p))), &
                          wk%u(:, :, FRAME_OF(p)), beta=1.0_dp)
         else
            call pic_gemm(wk%a(:, :, s), wk%tvb(:, :, ijk(B_LEFT(p)), ijk(B_RIGHT(p))), &
                          wk%u(:, :, FRAME_OF(p)), beta=1.0_dp)
         end if
      end do
   end subroutine forward_frames

   subroutine reverse_frames(wk, ijk)
      !! The adjoints of the six products from `ubar`: Abar += Ubar B'^T (exchanged back for A2'), Bbar += A'^T Ubar
      type(response_work_t), intent(inout) :: wk
      integer, intent(in) :: ijk(3)

      integer :: p, s

      do p = 1, N_PRODUCTS
         s = wk%slot_of(WHICH_SLICE(p))
         call pic_gemm(wk%ubar(:, :, FRAME_OF(p)), wk%tvb(:, :, ijk(B_LEFT(p)), ijk(B_RIGHT(p))), wk%dabar, transb="T")
         if (SWAPPED(p)) then
            wk%abar(:, :, s) = wk%abar(:, :, s) + swap_xy(wk%dabar, wk%nv)
            call pic_gemm(swap_xy(wk%a(:, :, s), wk%nv), wk%ubar(:, :, FRAME_OF(p)), &
                          wk%tvbbar(:, :, ijk(B_LEFT(p)), ijk(B_RIGHT(p))), transa="T", beta=1.0_dp)
         else
            wk%abar(:, :, s) = wk%abar(:, :, s) + wk%dabar
            call pic_gemm(wk%a(:, :, s), wk%ubar(:, :, FRAME_OF(p)), &
                          wk%tvbbar(:, :, ijk(B_LEFT(p)), ijk(B_RIGHT(p))), transa="T", beta=1.0_dp)
         end if
      end do
   end subroutine reverse_frames

   subroutine flush_slots(ints, resp, wk)
      !! The adjoint of every slice of the triple, contracted with the factors and dropped:
      !!   b_ov_bar(o x,P) += sum_{f y} Abar(x,y,f) b_vv(f y,P),  b_vv_bar(f y,P) += sum_x Abar(x,y,f) b_ov(o x,P),
      !!   t2bar(m,o,y,x) += Abar(x,y,v+m)
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_triples_response_t), intent(inout) :: resp
      type(response_work_t), intent(in) :: wk

      real(dp), allocatable :: af(:, :), bo(:, :), t(:, :)
      integer :: no, nv, s, o, x, y, f, m

      no = wk%no
      nv = wk%nv
      allocate (af(nv, nv*nv), bo(nv, ints%naux), t(nv, ints%naux))
      do s = 1, wk%nslot
         o = wk%orb(s)
         do y = 1, nv
            do f = 1, nv
               do x = 1, nv
                  af(x, f + nv*(y - 1)) = wk%abar(x + nv*(y - 1), f, s)
               end do
            end do
            do m = 1, no
               do x = 1, nv
                  resp%t2bar(m, o, y, x) = resp%t2bar(m, o, y, x) + wk%abar(x + nv*(y - 1), nv + m, s)
               end do
            end do
         end do
         do x = 1, nv
            bo(x, :) = ints%b_ov(o + no*(x - 1), :)
         end do
         call pic_gemm(af, ints%b_vv, t)
         do x = 1, nv
            resp%b_ov_bar(o + no*(x - 1), :) = resp%b_ov_bar(o + no*(x - 1), :) + t(x, :)
         end do
         call pic_gemm(af, bo, resp%b_vv_bar, transa="T", beta=1.0_dp)
      end do
   end subroutine flush_slots

   subroutine assemble_w(wk, w)
      !! W(a,b,c) = U1(a,b,c) + U2(a,c,b) + U3(b,c,a)
      type(response_work_t), intent(in) :: wk
      real(dp), intent(out) :: w(:, :, :)

      integer :: nv, a, b, c

      nv = wk%nv
      do c = 1, nv
         do b = 1, nv
            do a = 1, nv
               w(a, b, c) = wk%u(a + nv*(b - 1), c, 1) + wk%u(a + nv*(c - 1), b, 2) + wk%u(b + nv*(c - 1), a, 3)
            end do
         end do
      end do
   end subroutine assemble_w

   subroutine assemble_v_d(ints, amps, wk, ijk, v, d)
      !! V(abc) = (ia|jb) t1(kc) + (ia|kc) t1(jb) + (jb|kc) t1(ia) and D = e_i + e_j + e_k - e_a - e_b - e_c
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(response_work_t), intent(in) :: wk
      integer, intent(in) :: ijk(3)
      real(dp), intent(out) :: v(:, :, :), d(:, :, :)

      integer :: i, j, k, a, b, c

      i = ijk(1)
      j = ijk(2)
      k = ijk(3)
      do c = 1, wk%nv
         do b = 1, wk%nv
            do a = 1, wk%nv
               v(a, b, c) = wk%ovov(i, a, j, b)*amps%t1(k, c) + wk%ovov(i, a, k, c)*amps%t1(j, b) &
                            + wk%ovov(j, b, k, c)*amps%t1(i, a)
               d(a, b, c) = ints%eps_o(i) + ints%eps_o(j) + ints%eps_o(k) - ints%eps_v(a) - ints%eps_v(b) - ints%eps_v(c)
            end do
         end do
      end do
   end subroutine assemble_v_d

   subroutine apply_r6(x, y)
      !! y = R x: 4 x(abc) + x(bca) + x(cab) - 2 x(cba) - 2 x(acb) - 2 x(bac)
      real(dp), intent(in) :: x(:, :, :)
      real(dp), intent(out) :: y(:, :, :)

      integer :: n, a, b, c

      n = size(x, 1)
      do c = 1, n
         do b = 1, n
            do a = 1, n
               y(a, b, c) = 4.0_dp*x(a, b, c) + x(b, c, a) + x(c, a, b) &
                            - 2.0_dp*(x(c, b, a) + x(a, c, b) + x(b, a, c))
            end do
         end do
      end do
   end subroutine apply_r6

   subroutine triple_response(ints, amps, resp, wk, ijk)
      !! The pointwise part of one triple, after the frames: E(T), Wbar -> Ubar, the V adjoints (ovovbar, t1bar), and the
      !! diagonal of the density and the direct virtual pairs from dE/dD
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_triples_response_t), intent(inout) :: resp
      type(response_work_t), intent(inout) :: wk
      integer, intent(in) :: ijk(3)

      real(dp), allocatable :: w(:, :, :), v(:, :, :), d(:, :, :), rw(:, :, :), rwv(:, :, :), x(:, :, :)
      real(dp) :: c, vb, wb
      integer :: nv, i, j, k, a, b, q, mult

      nv = wk%nv
      i = ijk(1)
      j = ijk(2)
      k = ijk(3)
      allocate (w(nv, nv, nv), v(nv, nv, nv), d(nv, nv, nv), rw(nv, nv, nv), rwv(nv, nv, nv), x(nv, nv, nv))
      call assemble_w(wk, w)
      call assemble_v_d(ints, amps, wk, ijk, v, d)
      mult = 6
      if (i == j .or. j == k) mult = 3
      c = real(mult, dp)/3.0_dp
      call apply_r6(w, rw)
      rw = rw/d
      x = w + v
      call apply_r6(x, rwv)
      rwv = rwv/d
      x = x/d
      resp%e_t = resp%e_t + c*sum((w + v)*rw)
      ! Wbar = c R(2W + V)/D = c (R W/D + R(W + V)/D), then Ubar1(abc) = Ubar2(acb) = Ubar3(bca) = Wbar(abc)
      do q = 1, nv
         do b = 1, nv
            do a = 1, nv
               wb = c*(rw(a, b, q) + rwv(a, b, q))
               wk%ubar(a + nv*(b - 1), q, 1) = wb
               wk%ubar(a + nv*(q - 1), b, 2) = wb
               wk%ubar(b + nv*(q - 1), a, 3) = wb
            end do
         end do
      end do
      ! V -> ovov and t1, with Vbar = c R(W)/D
      do q = 1, nv
         do b = 1, nv
            do a = 1, nv
               vb = c*rw(a, b, q)
               wk%ovovbar(i, a, j, b) = wk%ovovbar(i, a, j, b) + vb*amps%t1(k, q)
               wk%ovovbar(i, a, k, q) = wk%ovovbar(i, a, k, q) + vb*amps%t1(j, b)
               wk%ovovbar(j, b, k, q) = wk%ovovbar(j, b, k, q) + vb*amps%t1(i, a)
               resp%t1bar(k, q) = resp%t1bar(k, q) + vb*wk%ovov(i, a, j, b)
               resp%t1bar(j, b) = resp%t1bar(j, b) + vb*wk%ovov(i, a, k, q)
               resp%t1bar(i, a) = resp%t1bar(i, a) + vb*wk%ovov(j, b, k, q)
            end do
         end do
      end do
      ! the denominators: dE/dD = -c (W + V) R(W) / D^2 into the diagonal of the density
      rwv = -c*x*rw
      wb = sum(rwv)
      resp%gamma_oo(i, i) = resp%gamma_oo(i, i) + wb
      resp%gamma_oo(j, j) = resp%gamma_oo(j, j) + wb
      resp%gamma_oo(k, k) = resp%gamma_oo(k, k) + wb
      do a = 1, nv
         resp%gamma_vv(a, a) = resp%gamma_vv(a, a) - sum(rwv(a, :, :)) - sum(rwv(:, a, :)) - sum(rwv(:, :, a))
      end do
      call direct_virtual_pairs(wk, c, x, rw)
   end subroutine triple_response

   subroutine direct_virtual_pairs(wk, c, x, rw)
      !! The numerator form of the virtual pairs of the list, one triple's share:
      !! 1/2 c sum over the three positions of [x(a,..) rw(b,..) + rw(a,..) x(b,..)], x = (W+V)/D, rw = R(W)/D
      type(response_work_t), intent(inout) :: wk
      real(dp), intent(in) :: c
      real(dp), intent(in) :: x(:, :, :), rw(:, :, :)

      real(dp) :: s
      integer :: n, a, b

      do n = 1, size(wk%vpair, 2)
         a = wk%vpair(1, n)
         b = wk%vpair(2, n)
         s = sum(x(a, :, :)*rw(b, :, :) + rw(a, :, :)*x(b, :, :)) &
             + sum(x(:, a, :)*rw(:, b, :) + rw(:, a, :)*x(:, b, :)) &
             + sum(x(:, :, a)*rw(:, :, b) + rw(:, :, a)*x(:, :, b))
         wk%vdir(n) = wk%vdir(n) + 0.5_dp*c*s
      end do
   end subroutine direct_virtual_pairs

   subroutine finish_adjoints(ints, resp, wk)
      !! After the triples: B' -> t2bar and ooovbar, then ooovbar and ovovbar -> the factors, then the symmetrisations
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_triples_response_t), intent(inout) :: resp
      type(response_work_t), intent(in) :: wk

      real(dp), allocatable :: ooovbar(:, :), t2s(:, :, :, :), sym(:, :)
      integer :: no, nv, o2, o3, w, f, m, i, j, a, b, p

      no = wk%no
      nv = wk%nv
      allocate (ooovbar(no*no, no*nv))
      do o3 = 1, no
         do o2 = 1, no
            do w = 1, nv
               do f = 1, nv
                  resp%t2bar(o3, o2, w, f) = resp%t2bar(o3, o2, w, f) + wk%tvbbar(f, w, o2, o3)
               end do
               do m = 1, no
                  ! ooovbar(o2,m,o3,w) = -Bbar_{o2 o3}(v+m,w), as the matrix (o2 m, o3 w)
                  ooovbar(o2 + no*(m - 1), o3 + no*(w - 1)) = -wk%tvbbar(nv + m, w, o2, o3)
               end do
            end do
         end do
      end do
      call pic_gemm(ooovbar, ints%b_ov, resp%b_oo_bar, beta=1.0_dp)
      call pic_gemm(ooovbar, ints%b_oo, resp%b_ov_bar, transa="T", beta=1.0_dp)
      call pic_gemm(reshape(wk%ovovbar, [no*nv, no*nv]), ints%b_ov, resp%b_ov_bar, beta=1.0_dp)
      call pic_gemm(reshape(wk%ovovbar, [no*nv, no*nv]), ints%b_ov, resp%b_ov_bar, transa="T", beta=1.0_dp)
      ! t2bar <- (t2bar + t2bar(j,i,b,a))/2
      allocate (t2s(no, no, nv, nv))
      do b = 1, nv
         do a = 1, nv
            do j = 1, no
               do i = 1, no
                  t2s(i, j, a, b) = 0.5_dp*(resp%t2bar(i, j, a, b) + resp%t2bar(j, i, b, a))
               end do
            end do
         end do
      end do
      resp%t2bar = t2s
      ! b_oo_bar, b_vv_bar <- symmetrised in the orbital pair
      allocate (sym(no*no, ints%naux))
      do p = 1, ints%naux
         do j = 1, no
            do i = 1, no
               sym(i + no*(j - 1), p) = 0.5_dp*(resp%b_oo_bar(i + no*(j - 1), p) + resp%b_oo_bar(j + no*(i - 1), p))
            end do
         end do
      end do
      resp%b_oo_bar = sym
      deallocate (sym)
      allocate (sym(nv*nv, ints%naux))
      do p = 1, ints%naux
         do b = 1, nv
            do a = 1, nv
               sym(a + nv*(b - 1), p) = 0.5_dp*(resp%b_vv_bar(a + nv*(b - 1), p) + resp%b_vv_bar(b + nv*(a - 1), p))
            end do
         end do
      end do
      resp%b_vv_bar = sym
   end subroutine finish_adjoints

   subroutine rotation_numerators(ints, amps, resp, mo, mv)
      !! M(p,q) = A(p,q) - A(q,p) of the invariance identity (module header), for the occupied and the virtual index
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_triples_response_t), intent(in) :: resp
      real(dp), intent(out) :: mo(:, :), mv(:, :)

      real(dp), allocatable :: ao(:, :), av(:, :)
      integer :: no, nv, p, q, k, a, c

      no = ints%no
      nv = ints%nv
      allocate (ao(no, no), av(nv, nv))
      do q = 1, no
         do p = 1, no
            ao(p, q) = sum(resp%t1bar(p, :)*amps%t1(q, :)) + 2.0_dp*sum(resp%t2bar(p, :, :, :)*amps%t2(q, :, :, :))
            do k = 1, no
               ao(p, q) = ao(p, q) + 2.0_dp*sum(resp%b_oo_bar(p + no*(k - 1), :)*ints%b_oo(q + no*(k - 1), :))
            end do
            do a = 1, nv
               ao(p, q) = ao(p, q) + sum(resp%b_ov_bar(p + no*(a - 1), :)*ints%b_ov(q + no*(a - 1), :))
            end do
         end do
      end do
      do q = 1, nv
         do p = 1, nv
            av(p, q) = sum(resp%t1bar(:, p)*amps%t1(:, q)) + 2.0_dp*sum(resp%t2bar(:, :, p, :)*amps%t2(:, :, q, :))
            do c = 1, nv
               av(p, q) = av(p, q) + 2.0_dp*sum(resp%b_vv_bar(p + nv*(c - 1), :)*ints%b_vv(q + nv*(c - 1), :))
            end do
            do k = 1, no
               av(p, q) = av(p, q) + sum(resp%b_ov_bar(k + no*(p - 1), :)*ints%b_ov(k + no*(q - 1), :))
            end do
         end do
      end do
      mo = ao - transpose(ao)
      mv = av - transpose(av)
   end subroutine rotation_numerators

   subroutine triple_x_rw(ints, amps, wk, orbs, x, rw)
      !! x = (W + V)/D and rw = R(W)/D of the triple of orbitals `orbs` in any order and with equal orbitals allowed,
      !! the virtual index of each array position belonging to the orbital of that position
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(response_work_t), intent(inout) :: wk
      integer, intent(in) :: orbs(3)
      real(dp), intent(out) :: x(:, :, :), rw(:, :, :)

      real(dp), allocatable :: w(:, :, :), v(:, :, :), d(:, :, :), xs(:, :, :), rs(:, :, :)
      integer :: sorted(3), pos(3), y(3)
      integer(int_index) :: order(3)
      integer :: nv, n, i1, i2, i3

      nv = wk%nv
      ! descending, equal orbitals keeping their places (sort_index is stable); order(n) is the position in `orbs` of
      ! the n-th of them. It sorts its argument in place, so a copy
      sorted = orbs
      call sort_index(sorted, order, reverse=.true.)
      allocate (w(nv, nv, nv), v(nv, nv, nv), d(nv, nv, nv), xs(nv, nv, nv), rs(nv, nv, nv))
      call load_slots(ints, amps, wk, sorted)
      call forward_frames(wk, sorted)
      call assemble_w(wk, w)
      call assemble_v_d(ints, amps, wk, sorted, v, d)
      call apply_r6(w, rs)
      rs = rs/d
      xs = (w + v)/d
      do i3 = 1, nv
         do i2 = 1, nv
            do i1 = 1, nv
               pos = [i1, i2, i3]
               do n = 1, 3
                  y(n) = pos(order(n))
               end do
               x(i1, i2, i3) = xs(y(1), y(2), y(3))
               rw(i1, i2, i3) = rs(y(1), y(2), y(3))
            end do
         end do
      end do
   end subroutine triple_x_rw

   function direct_occupied(ints, amps, wk, p, q) result(element)
      !! gamma(p,q) = -sum_{l >= m} weight sum_abc [x(plm) rw(qlm) + rw(plm) x(qlm)] / 2, weight 1 for l = m, else 2
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(response_work_t), intent(inout) :: wk
      integer, intent(in) :: p, q
      real(dp) :: element

      real(dp), allocatable :: xp(:, :, :), rp(:, :, :), xq(:, :, :), rq(:, :, :)
      real(dp) :: weight
      integer :: nv, l, m

      nv = wk%nv
      allocate (xp(nv, nv, nv), rp(nv, nv, nv), xq(nv, nv, nv), rq(nv, nv, nv))
      element = 0.0_dp
      do l = 1, wk%no
         do m = 1, l
            weight = 2.0_dp
            if (l == m) weight = 1.0_dp
            call triple_x_rw(ints, amps, wk, [p, l, m], xp, rp)
            call triple_x_rw(ints, amps, wk, [q, l, m], xq, rq)
            element = element - 0.5_dp*weight*(sum(xp*rq) + sum(rp*xq))
         end do
      end do
   end function direct_occupied

   subroutine offdiagonal(ints, amps, resp, wk, o)
      !! The off-diagonal blocks of gamma_oo and gamma_vv: invariance identity, or the numerator form for pairs below the
      !! threshold (all pairs with `all_direct`)
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_amps_t), intent(in) :: amps
      type(trc_rccsd_triples_response_t), intent(inout) :: resp
      type(response_work_t), intent(inout) :: wk
      type(trc_rccsd_triples_response_options_t), intent(in) :: o

      real(dp), allocatable :: mo(:, :), mv(:, :)
      real(dp) :: gap, element
      integer :: no, nv, p, q, n

      no = ints%no
      nv = ints%nv
      allocate (mo(no, no), mv(nv, nv))
      call rotation_numerators(ints, amps, resp, mo, mv)
      resp%n_direct_vv = 0
      resp%n_direct_oo = 0
      resp%direct_vs_invariance = 0.0_dp
      do n = 1, size(wk%vpair, 2)
         p = wk%vpair(1, n)
         q = wk%vpair(2, n)
         gap = ints%eps_v(p) - ints%eps_v(q)
         element = wk%vdir(n)
         if (abs(gap) >= o%direct_threshold) then
            resp%direct_vs_invariance = max(resp%direct_vs_invariance, abs(element - mv(p, q)/(2.0_dp*gap)))
         else
            resp%n_direct_vv = resp%n_direct_vv + 1
         end if
         resp%gamma_vv(p, q) = element
         resp%gamma_vv(q, p) = element
      end do
      do p = 1, nv
         do q = 1, p - 1
            gap = ints%eps_v(p) - ints%eps_v(q)
            if (.not. (o%all_direct .or. abs(gap) < o%direct_threshold)) then
               resp%gamma_vv(p, q) = mv(p, q)/(2.0_dp*gap)
               resp%gamma_vv(q, p) = resp%gamma_vv(p, q)
            end if
         end do
      end do
      do p = 1, no
         do q = 1, p - 1
            gap = ints%eps_o(p) - ints%eps_o(q)
            if (o%all_direct .or. abs(gap) < o%direct_threshold) then
               element = direct_occupied(ints, amps, wk, p, q)
               if (abs(gap) >= o%direct_threshold) then
                  resp%direct_vs_invariance = max(resp%direct_vs_invariance, abs(element - mo(p, q)/(2.0_dp*gap)))
               else
                  resp%n_direct_oo = resp%n_direct_oo + 1
               end if
            else
               element = mo(p, q)/(2.0_dp*gap)
            end if
            resp%gamma_oo(p, q) = element
            resp%gamma_oo(q, p) = element
         end do
      end do
   end subroutine offdiagonal

   subroutine outputs(ints, resp)
      !! The outputs in the conventions of the Lambda equations and of g3
      type(trc_rccsd_ints_t), intent(in) :: ints
      type(trc_rccsd_triples_response_t), intent(inout) :: resp

      integer :: no, nv, i, j, a, b

      no = ints%no
      nv = ints%nv
      allocate (resp%l1_source(no, nv), resp%l2_source(no, no, nv, nv))
      do a = 1, nv
         do i = 1, no
            resp%l1_source(i, a) = 0.5_dp*resp%t1bar(i, a)/(ints%eps_o(i) - ints%eps_v(a))
         end do
      end do
      do b = 1, nv
         do a = 1, nv
            do j = 1, no
               do i = 1, no
                  resp%l2_source(i, j, a, b) = (2.0_dp*resp%t2bar(i, j, a, b) + resp%t2bar(j, i, a, b))/3.0_dp &
                                               /(ints%eps_o(i) + ints%eps_o(j) - ints%eps_v(a) - ints%eps_v(b))
               end do
            end do
         end do
      end do
      resp%g3_oo = resp%b_oo_bar
      resp%g3_ov = 0.5_dp*resp%b_ov_bar
      resp%g3_vv = resp%b_vv_bar
   end subroutine outputs

end module trc_rccsd_triples_response
