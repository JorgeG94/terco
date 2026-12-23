!
! The ECP Hessian's kernels (inc/trc_ecp_hess_block.inc) for
! shells of f and below: every one of a basis of s and p functions, and all but the
! twice raised one of a basis with d.
! Modules of their own for the reason trc_ecp_gbra is one: the per-thread stack grows with the block, and
! the device reserves the largest a launch needs for every thread.
!
#include "inc/trc_dc_index.inc"

module trc_ecp_hess_f
   use pic_types, only: dp, int64
   use trc_ecp_quadrature, only: ECP_LMAX, ECP_NRS
   use trc_ecp_angular, only: ECP_ORB_LMAX, CART_POW_Y, CART_POW_Z, &
                              ecp_type1_rad_ang, ecp_type2_facs_ang
   use trc_ecp_grad_types, only: trc_ecp_channels_t, trc_ecp_deriv_basis_t
   use trc_ecp_hess_types, only: trc_ecp_hess_shells_t, trc_ecp_hess_tasks_t, trc_ecp_hess_cache_t, &
                                 ECP_HESS_TERMS, ECP_HESS_COMPONENTS
   use trc_ecp_radial, only: ecp_radial_type1_static_facs, ecp_radial_type1_rad_part_levels, &
                             ecp_radial_type2_facs_rad, ecp_radial_type2_lab_levels, ECP_NLEVEL
   implicit none
   private
   public :: trc_ecp_hess_f_second, trc_ecp_hess_f_first

   interface trc_ecp_hess_f_second
      module procedure second_tasks
   end interface trc_ecp_hess_f_second

   interface trc_ecp_hess_f_first
      module procedure first_tasks
   end interface trc_ecp_hess_f_first

   integer, parameter :: ECP_BLOCK_LBRA = ECP_ORB_LMAX, ECP_BLOCK_LKET = ECP_ORB_LMAX
   !! This module's instance of the block kernels (trc_ecp_block_sizes.inc).
#include "inc/trc_ecp_block_sizes.inc"

contains

#include "inc/trc_ecp_block.inc"
#include "inc/trc_ecp_hess_block.inc"

end module trc_ecp_hess_f
