module uccsd_oracle
   !!
   !! A dense, host-only, spin-orbital CCSD update for the open-shell RI-CCSD checks (check_uccsd_run): the
   !! reference the device update (src/post_hf/ccsd/trc_uccsd_update.F90) is compared with block by block.
   !!
   !! It shares nothing with the device code but the fitted factors: the antisymmetrised integrals
   !! <pq||rs> = (pr|qs) - (ps|qr) over all active spin orbitals are built whole from b_oo, b_ov and b_vv of each
   !! spin, (pr|qs) = sum_P B(pr,P) B(qs,P) when p, r and q, s have equal spins, and the update is the
   !! Stanton-Gauss form (J. Chem. Phys. 94, 4334 (1991)) as Crawford's psi4numpy tutorial writes it, with tau,
   !! tau~, F_ae, F_mi, F_me, W_mnij, W_abef and W_mbej, no T1 dressing and no factor form. The reference Fock is
   !! diag(eps) (canonical UHF orbitals); the Jacobi step leaves the eps diagonals out of F_ae and F_mi and divides
   !! by D, so t' = R'/D as pyscf. Sizes: n^4 doubles of integrals (n the active spin orbitals; 62 for HO2
   !! cc-pVDZ, 118 MB), fine for the test molecules only.
   !!
   !! Spin orbitals: occupied alpha 1..oa, then beta; virtual alpha 1..va, then beta (offset by O = oa + ob in the
   !! full index).
   !!
   use pic_types, only: dp
   use trc_uccsd_ints, only: trc_uccsd_ints_t, UCCSD_ALPHA, UCCSD_BETA
   implicit none
   private
   public :: oracle_update, oracle_bt

contains

   subroutine oracle_bt(b_oo, b_ov, b_vv, no, nv, naux, t1, bt)
      !! The T1-dressed factor of one spin over its active orbitals (occupied first), directly:
      !! bt(p,q,P) = sum_rs (1 - T^T)(r,p) B(r,s,P) (1 + T)(s,q), T(a,i) = t1(i,a) the singles as an orbital matrix
      integer, intent(in) :: no, nv, naux
      real(dp), intent(in) :: b_oo(no, no, naux), b_ov(no, nv, naux), b_vv(nv, nv, naux), t1(no, nv)
      real(dp), intent(out) :: bt(no + nv, no + nv, naux)
      real(dp), allocatable :: full(:, :), lp(:, :), lh(:, :)
      integer :: n, p, i, a

      n = no + nv
      allocate (full(n, n), lp(n, n), lh(n, n))
      lp = 0.0_dp
      lh = 0.0_dp
      do p = 1, n
         lp(p, p) = 1.0_dp
         lh(p, p) = 1.0_dp
      end do
      do a = 1, nv
         do i = 1, no
            ! (1 - T^T)(i, a) = -t(i,a), (1 + T)(a, i) = t(i,a)
            lp(i, no + a) = -t1(i, a)
            lh(no + a, i) = t1(i, a)
         end do
      end do
      do p = 1, naux
         full(1:no, 1:no) = b_oo(:, :, p)
         full(1:no, no + 1:n) = b_ov(:, :, p)
         full(no + 1:n, 1:no) = transpose(b_ov(:, :, p))
         full(no + 1:n, no + 1:n) = b_vv(:, :, p)
         bt(:, :, p) = matmul(transpose(lp), matmul(full, lh))
      end do
   end subroutine oracle_bt

   subroutine oracle_update(ints, t1a, t1b, t2aa, t2ab, t2bb, n1a, n1b, n2aa, n2ab, n2bb)
      !! One Jacobi step from the spin blocks, through the spin-orbital equations, back to spin blocks
      type(trc_uccsd_ints_t), intent(in) :: ints
      real(dp), intent(in) :: t1a(:, :), t1b(:, :), t2aa(:, :, :, :), t2ab(:, :, :, :), t2bb(:, :, :, :)
      real(dp), intent(out) :: n1a(:, :), n1b(:, :), n2aa(:, :, :, :), n2ab(:, :, :, :), n2bb(:, :, :, :)

      real(dp), allocatable :: g(:, :, :, :), eps(:), t1(:, :), t2(:, :, :, :), r1(:, :), r2(:, :, :, :)
      integer :: oa, ob, va, vb, no, nv, i, j, a, b

      oa = ints%spin(UCCSD_ALPHA)%no
      va = ints%spin(UCCSD_ALPHA)%nv
      ob = ints%spin(UCCSD_BETA)%no
      vb = ints%spin(UCCSD_BETA)%nv
      no = oa + ob
      nv = va + vb
      call build_g(ints, g, eps)
      allocate (t1(no, nv), t2(no, no, nv, nv), r1(no, nv), r2(no, no, nv, nv))
      t1 = 0.0_dp
      t2 = 0.0_dp
      t1(1:oa, 1:va) = t1a
      t1(oa + 1:no, va + 1:nv) = t1b
      t2(1:oa, 1:oa, 1:va, 1:va) = t2aa
      t2(oa + 1:no, oa + 1:no, va + 1:nv, va + 1:nv) = t2bb
      do b = 1, vb
         do a = 1, va
            do j = 1, ob
               do i = 1, oa
                  t2(i, oa + j, a, va + b) = t2ab(i, j, a, b)
                  t2(oa + j, i, a, va + b) = -t2ab(i, j, a, b)
                  t2(i, oa + j, va + b, a) = -t2ab(i, j, a, b)
                  t2(oa + j, i, va + b, a) = t2ab(i, j, a, b)
               end do
            end do
         end do
      end do
      call so_update(no, nv, g, eps, t1, t2, r1, r2)
      n1a = r1(1:oa, 1:va)
      n1b = r1(oa + 1:no, va + 1:nv)
      n2aa = r2(1:oa, 1:oa, 1:va, 1:va)
      n2bb = r2(oa + 1:no, oa + 1:no, va + 1:nv, va + 1:nv)
      n2ab = r2(1:oa, oa + 1:no, 1:va, va + 1:nv)
   end subroutine oracle_update

   subroutine build_g(ints, g, eps)
      !! g(p,q,r,s) = <pq||rs> over all active spin orbitals, occupied (alpha, beta) then virtual (alpha, beta), and
      !! their orbital energies
      type(trc_uccsd_ints_t), intent(in) :: ints
      real(dp), allocatable, intent(out) :: g(:, :, :, :), eps(:)

      real(dp), allocatable :: bso(:, :, :), jmat(:, :), b2(:, :), b2t(:, :)
      integer :: oa, ob, va, vb, no, n, np, p, q, r, s, sp, xs(2), k
      integer, allocatable :: spin_of(:), spatial(:)

      oa = ints%spin(UCCSD_ALPHA)%no
      va = ints%spin(UCCSD_ALPHA)%nv
      ob = ints%spin(UCCSD_BETA)%no
      vb = ints%spin(UCCSD_BETA)%nv
      no = oa + ob
      n = no + va + vb
      np = ints%naux
      allocate (spin_of(n), spatial(n), eps(n))
      ! (spin, index into that spin's occupied-then-virtual list) of each spin orbital
      do p = 1, oa
         spin_of(p) = 1
         spatial(p) = p
         eps(p) = ints%spin(1)%eps_o(p)
      end do
      do p = 1, ob
         spin_of(oa + p) = 2
         spatial(oa + p) = p
         eps(oa + p) = ints%spin(2)%eps_o(p)
      end do
      do p = 1, va
         spin_of(no + p) = 1
         spatial(no + p) = oa + p
         eps(no + p) = ints%spin(1)%eps_v(p)
      end do
      do p = 1, vb
         spin_of(no + va + p) = 2
         spatial(no + va + p) = ob + p
         eps(no + va + p) = ints%spin(2)%eps_v(p)
      end do
      allocate (bso(n, n, np))
      bso = 0.0_dp
      do q = 1, n
         do p = 1, n
            if (spin_of(p) /= spin_of(q)) cycle
            sp = spin_of(p)
            xs = [spatial(p), spatial(q)]
            do k = 1, np
               bso(p, q, k) = factor(sp, xs(1), xs(2), k)
            end do
         end do
      end do
      ! jmat = B B^T over the flattened (p,q) index, a column at a time: ifx 2025.0 put the whole-array
      ! matmul(reshape(bso), transpose(reshape(bso))) temporaries on the stack and segfaulted at nh2's size.
      allocate (b2(n*n, np), b2t(np, n*n))
      b2 = reshape(bso, [n*n, np])
      b2t = transpose(b2)
      deallocate (bso)
      allocate (jmat(n*n, n*n))
      do q = 1, n*n
         jmat(:, q) = matmul(b2, b2t(:, q))
      end do
      deallocate (b2, b2t)
      allocate (g(n, n, n, n))
      ! <pq||rs> = (pr|qs) - (ps|qr), jmat((p,r),(q,s)) = (pr|qs)
      do s = 1, n
         do r = 1, n
            do q = 1, n
               do p = 1, n
                  g(p, q, r, s) = jmat(p + n*(r - 1), q + n*(s - 1)) - jmat(p + n*(s - 1), q + n*(r - 1))
               end do
            end do
         end do
      end do

   contains

      function factor(spn, x, y, kk) result(v)
         !! B(x,y,P) of spin spn over its occupied-then-virtual orbitals, from the stored blocks
         integer, intent(in) :: spn, x, y, kk
         real(dp) :: v
         integer :: o, nvs

         o = ints%spin(spn)%no
         nvs = ints%spin(spn)%nv
         if (x <= o .and. y <= o) then
            v = ints%spin(spn)%b_oo(x + o*(y - 1), kk)
         else if (x <= o) then
            v = ints%spin(spn)%b_ov(x + o*(y - o - 1), kk)
         else if (y <= o) then
            v = ints%spin(spn)%b_ov(y + o*(x - o - 1), kk)
         else
            v = ints%spin(spn)%b_vv((x - o) + nvs*(y - o - 1), kk)
         end if
      end function factor
   end subroutine build_g

   subroutine so_update(no, nv, g, eps, t1, t2, t1n, t2n)
      !! The Stanton-Gauss update in spin orbitals (module header); g over the full index, occupied first
      integer, intent(in) :: no, nv
      real(dp), intent(in) :: g(:, :, :, :), eps(:), t1(no, nv), t2(no, no, nv, nv)
      real(dp), intent(out) :: t1n(no, nv), t2n(no, no, nv, nv)

      real(dp), allocatable :: tau(:, :, :, :), taut(:, :, :, :), fae(:, :), fmi(:, :), fme(:, :)
      real(dp), allocatable :: wmnij(:, :, :, :), wabef(:, :, :, :), wmbej(:, :, :, :), oovv(:, :, :, :)
      real(dp), allocatable :: x2(:, :, :, :), vvvv(:, :, :, :), tau2(:, :), oovv2(:, :)
      real(dp) :: s, d
      integer :: i, j, a, b, m, n, e, f, o

      o = no
      allocate (tau(no, no, nv, nv), taut(no, no, nv, nv))
      do b = 1, nv
         do a = 1, nv
            do j = 1, no
               do i = 1, no
                  tau(i, j, a, b) = t2(i, j, a, b) + t1(i, a)*t1(j, b) - t1(i, b)*t1(j, a)
                  taut(i, j, a, b) = t2(i, j, a, b) + 0.5_dp*(t1(i, a)*t1(j, b) - t1(i, b)*t1(j, a))
               end do
            end do
         end do
      end do
      allocate (oovv(no, no, nv, nv))
      oovv = g(1:o, 1:o, o + 1:o + nv, o + 1:o + nv)

      ! F_me, F_ae, F_mi (f is diagonal: its off-diagonal and ov parts are 0, its diagonal is left out)
      allocate (fme(no, nv), fae(nv, nv), fmi(no, no))
      do e = 1, nv
         do m = 1, no
            s = 0.0_dp
            do f = 1, nv
               do n = 1, no
                  s = s + t1(n, f)*oovv(m, n, e, f)
               end do
            end do
            fme(m, e) = s
         end do
      end do
      do e = 1, nv
         do a = 1, nv
            s = 0.0_dp
            do f = 1, nv
               do m = 1, no
                  s = s + t1(m, f)*g(m, o + a, o + f, o + e)
               end do
            end do
            do f = 1, nv
               do n = 1, no
                  do m = 1, no
                     s = s - 0.5_dp*taut(m, n, a, f)*oovv(m, n, e, f)
                  end do
               end do
            end do
            fae(a, e) = s
         end do
      end do
      do i = 1, no
         do m = 1, no
            s = 0.0_dp
            do e = 1, nv
               do n = 1, no
                  s = s + t1(n, e)*g(m, n, i, o + e)
               end do
            end do
            do f = 1, nv
               do e = 1, nv
                  do n = 1, no
                     s = s + 0.5_dp*taut(i, n, e, f)*oovv(m, n, e, f)
                  end do
               end do
            end do
            fmi(m, i) = s
         end do
      end do

      ! W_mnij
      allocate (wmnij(no, no, no, no))
      do j = 1, no
         do i = 1, no
            do n = 1, no
               do m = 1, no
                  s = g(m, n, i, j)
                  do e = 1, nv
                     s = s + t1(j, e)*g(m, n, i, o + e) - t1(i, e)*g(m, n, j, o + e)
                  end do
                  do f = 1, nv
                     do e = 1, nv
                        s = s + 0.25_dp*tau(i, j, e, f)*oovv(m, n, e, f)
                     end do
                  end do
                  wmnij(m, n, i, j) = s
               end do
            end do
         end do
      end do
      ! W_abef = <ab||ef> - P(ab) t(m,b) <am||ef> + 1/4 tau(mn,ab) <mn||ef>, the last a column (e,f) at
      ! a time over the flattened (m,n) index: ifx 2025.0 put the whole-array
      ! matmul(transpose(reshape(tau)), reshape(oovv)) temporaries (nv**4) on the stack and segfaulted at
      ! nh2's size, as build_g's did. tau2 is kept for the tau W_abef term of T2.
      allocate (vvvv(nv, nv, nv, nv), wabef(nv, nv, nv, nv), tau2(no*no, nv*nv), oovv2(no*no, nv*nv))
      vvvv = g(o + 1:o + nv, o + 1:o + nv, o + 1:o + nv, o + 1:o + nv)
      tau2 = reshape(tau, [no*no, nv*nv])
      oovv2 = reshape(oovv, [no*no, nv*nv])
      do f = 1, nv
         do e = 1, nv
            wabef(:, :, e, f) = reshape(0.25_dp*matmul(oovv2(:, e + (f - 1)*nv), tau2), [nv, nv])
         end do
      end do
      deallocate (oovv2)
      do f = 1, nv
         do e = 1, nv
            do b = 1, nv
               do a = 1, nv
                  s = vvvv(a, b, e, f)
                  do m = 1, no
                     s = s - t1(m, b)*g(o + a, m, o + e, o + f) + t1(m, a)*g(o + b, m, o + e, o + f)
                  end do
                  wabef(a, b, e, f) = wabef(a, b, e, f) + s
               end do
            end do
         end do
      end do
      deallocate (vvvv)
      ! W_mbej
      allocate (wmbej(no, nv, nv, no))
      do j = 1, no
         do e = 1, nv
            do b = 1, nv
               do m = 1, no
                  s = g(m, o + b, o + e, j)
                  do f = 1, nv
                     s = s + t1(j, f)*g(m, o + b, o + e, o + f)
                  end do
                  do n = 1, no
                     s = s - t1(n, b)*g(m, n, o + e, j)
                  end do
                  do f = 1, nv
                     do n = 1, no
                        s = s - (0.5_dp*t2(j, n, f, b) + t1(j, f)*t1(n, b))*oovv(m, n, e, f)
                     end do
                  end do
                  wmbej(m, b, e, j) = s
               end do
            end do
         end do
      end do

      ! T1
      do a = 1, nv
         do i = 1, no
            s = 0.0_dp
            do e = 1, nv
               s = s + t1(i, e)*fae(a, e)
            end do
            do m = 1, no
               s = s - t1(m, a)*fmi(m, i)
            end do
            do e = 1, nv
               do m = 1, no
                  s = s + t2(i, m, a, e)*fme(m, e)
               end do
            end do
            do f = 1, nv
               do n = 1, no
                  s = s - t1(n, f)*g(n, o + a, i, o + f)
               end do
            end do
            do f = 1, nv
               do e = 1, nv
                  do m = 1, no
                     s = s - 0.5_dp*t2(i, m, e, f)*g(m, o + a, o + e, o + f)
                  end do
               end do
            end do
            do e = 1, nv
               do n = 1, no
                  do m = 1, no
                     s = s - 0.5_dp*t2(m, n, a, e)*g(n, m, o + e, i)
                  end do
               end do
            end do
            t1n(i, a) = s/(eps(i) - eps(o + a))
         end do
      end do

      ! T2: x2 holds the terms that P(ij) and/or P(ab) act on, assembled below
      ! 1/2 tau(ij,ef) W_abef, a column (a,b) at a time (see W_abef above for why not one matmul)
      do b = 1, nv
         do a = 1, nv
            t2n(:, :, a, b) = reshape(0.5_dp*matmul(tau2, reshape(wabef(a, b, :, :), [nv*nv])), [no, no])
         end do
      end do
      deallocate (tau2)
      allocate (x2(no, no, nv, nv))
      do b = 1, nv
         do a = 1, nv
            do j = 1, no
               do i = 1, no
                  s = oovv(i, j, a, b)
                  do n = 1, no
                     do m = 1, no
                        s = s + 0.5_dp*tau(m, n, a, b)*wmnij(m, n, i, j)
                     end do
                  end do
                  t2n(i, j, a, b) = t2n(i, j, a, b) + s
               end do
            end do
         end do
      end do
      ! P(ab) terms: sum_e t(ij,ae) (F_be - 1/2 t(m,b) F_me) - t(m,a) <mb||ij>
      do b = 1, nv
         do a = 1, nv
            do j = 1, no
               do i = 1, no
                  s = 0.0_dp
                  do e = 1, nv
                     d = fae(b, e)
                     do m = 1, no
                        d = d - 0.5_dp*t1(m, b)*fme(m, e)
                     end do
                     s = s + t2(i, j, a, e)*d
                  end do
                  do m = 1, no
                     s = s - t1(m, a)*g(m, o + b, i, j)
                  end do
                  x2(i, j, a, b) = s
               end do
            end do
         end do
      end do
      t2n = t2n + x2 - reshape(x2, shape(x2), order=[1, 2, 4, 3])
      ! P(ij) terms: - sum_m t(im,ab) (F_mj + 1/2 t(j,e) F_me) + t(i,e) <ab||ej>
      do b = 1, nv
         do a = 1, nv
            do j = 1, no
               do i = 1, no
                  s = 0.0_dp
                  do m = 1, no
                     d = fmi(m, j)
                     do e = 1, nv
                        d = d + 0.5_dp*t1(j, e)*fme(m, e)
                     end do
                     s = s - t2(i, m, a, b)*d
                  end do
                  do e = 1, nv
                     s = s + t1(i, e)*g(o + a, o + b, o + e, j)
                  end do
                  x2(i, j, a, b) = s
               end do
            end do
         end do
      end do
      t2n = t2n + x2 - reshape(x2, shape(x2), order=[2, 1, 3, 4])
      ! P(ij) P(ab): sum_me t(im,ae) W_mbej - t(i,e) t(m,a) <mb||ej>
      do b = 1, nv
         do a = 1, nv
            do j = 1, no
               do i = 1, no
                  s = 0.0_dp
                  do e = 1, nv
                     do m = 1, no
                        s = s + t2(i, m, a, e)*wmbej(m, b, e, j) - t1(i, e)*t1(m, a)*g(m, o + b, o + e, j)
                     end do
                  end do
                  x2(i, j, a, b) = s
               end do
            end do
         end do
      end do
      t2n = t2n + x2 - reshape(x2, shape(x2), order=[2, 1, 3, 4]) - reshape(x2, shape(x2), order=[1, 2, 4, 3]) + &
            reshape(x2, shape(x2), order=[2, 1, 4, 3])
      do b = 1, nv
         do a = 1, nv
            do j = 1, no
               do i = 1, no
                  t2n(i, j, a, b) = t2n(i, j, a, b)/(eps(i) + eps(j) - eps(o + a) - eps(o + b))
               end do
            end do
         end do
      end do
   end subroutine so_update

end module uccsd_oracle
