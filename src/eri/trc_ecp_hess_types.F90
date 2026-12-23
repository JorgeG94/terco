module trc_ecp_hess_types
   !!
   !! The data of the ECP Hessian (trc_ecp_hess), for its three kernel modules (trc_ecp_hess_f, _g,
   !! _h). trc_ecp_hess maps every array.
   !!
   use pic_types, only: dp, int64
   implicit none
   private
   public :: trc_ecp_hess_shells_t, trc_ecp_hess_tasks_t, trc_ecp_hess_cache_t
   public :: ECP_HESS_TERMS, ECP_HESS_COMPONENTS

   integer, parameter :: ECP_HESS_TERMS = 2
   !! AOs whose derivative one function of a derivative shell can be a term of, per component: d2/dxdy
   !! of x^a y^b reaches x^(a+1) y^(b-1), and from another (a, b), x^(a-1) y^(b+1).
   integer, parameter :: ECP_HESS_COMPONENTS = 6
   !! xx, xy, xz, yy, yz, zz of a second derivative; x, y, z of a first; one of none.

   type :: trc_ecp_hess_shells_t
      !! What the kernels need of the real and derivative shells besides trc_ecp_deriv_basis_t's
      !! shell arrays. Shell s holds derivatives of order(s) = 0, 1 or 2 of one real shell:
      !! d(mu)/dR = sum of coef*(function) over the terms with ao = mu.
      integer :: ns = 0, natm = 0, nao = 0
      integer :: nf = 0
      !! Functions `ao` and `coef` hold per shell.
      integer, allocatable :: order(:)
      integer, allocatable :: at(:)
      !! (shell) its atom.
      integer, allocatable :: ao(:, :, :, :)
      !! (term, component, lexicographic function, shell), 1 where there is none.
      real(dp), allocatable :: coef(:, :, :, :)
      !! Zero where there is none.
      integer :: nslot = 1
      integer, allocatable :: slot(:)
      !! (atom) its derivative matrices among nslot atoms', 0 if none are wanted.
   end type trc_ecp_hess_shells_t

   type :: trc_ecp_hess_tasks_t
      !! One chunk's tasks, each a (bra shell, ket shell, ECP atom) triple, sorted by kernel module and
      !! within it by angular momenta.
      integer :: n = 0
      integer :: range(2, 3) = 0
      !! (first and last, module f, g, h)
      real(dp) :: weight = 1.0_dp
      !! Of every contribution: zero in a trial launch.
      integer, allocatable :: bra(:), ket(:), atm(:)
      integer, allocatable :: ci(:), cj(:)
      !! The cache columns of the bra's and the ket's first channel group on the atom.
      integer, allocatable :: failed(:)
      !! 1 where a radial integral did not converge.
   end type trc_ecp_hess_tasks_t

   type :: trc_ecp_hess_cache_t
      !! K1b's factors (trc_ecp's header), one column per (shell, channel group), each as long as its
      !! own angular momenta need: the centre shifts of a local group; the radial factors and then the
      !! angular ones of a projected one.
      integer :: ncol = 0
      integer(int64) :: nx = 0
      integer, allocatable :: sh(:), grp(:)
      integer(int64), allocatable :: off(:)
      !! (column) elements of `x` before it.
      real(dp), allocatable :: x(:)
      !! With the longest column's length to spare at the end: the block kernels' dummies have their
      !! module's ceiling as extent.
   end type trc_ecp_hess_cache_t

end module trc_ecp_hess_types
