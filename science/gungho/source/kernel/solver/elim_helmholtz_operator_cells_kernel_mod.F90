!-----------------------------------------------------------------------------
! (c) Crown copyright 2026 Met Office. All rights reserved.
! The file LICENCE, distributed with this code, contains details of the terms
! under which the code may be used.
!-----------------------------------------------------------------------------

!> @brief Compute the coefficients of the Helmholtz operator for lowest-order
!!        elements.
!> @details The kernel in elim_helmholtz_operator_kernel_mod needs the
!!          entries of an operator in the neighbouring cells, and PSyclone
!!          does not provide stencils for operators (issue #1103). This
!!          kernel reads the neighbours of each cell from a field, and passes
!!          them on. PSyclone can then generate the loop, which lets it run
!!          on a GPU.
module elim_helmholtz_operator_cells_kernel_mod

  use argument_mod,      only : arg_type,                   &
                                GH_FIELD, GH_OPERATOR,      &
                                GH_SCALAR,                  &
                                GH_REAL, GH_READ, GH_WRITE, &
                                STENCIL, CROSS, CELL_COLUMN, &
                                ANY_DISCONTINUOUS_SPACE_1
  use constants_mod,     only : i_def, r_solver
  use fs_continuity_mod, only : W2, W3
  use kernel_mod,        only : kernel_type
  use elim_helmholtz_operator_kernel_mod, &
                         only : elim_helmholtz_operator_code

  implicit none

  private

  !---------------------------------------------------------------------------
  ! Public types
  !---------------------------------------------------------------------------

  type, public, extends(kernel_type) :: elim_helmholtz_operator_cells_kernel_type
    private
    type(arg_type) :: meta_args(12) = (/ &
         arg_type(GH_FIELD*9,  GH_REAL,    GH_WRITE, W3),                        & ! Helmholtz operator
         arg_type(GH_FIELD,    GH_REAL,    GH_READ,  W2, STENCIL(CROSS)),        & ! hb_lumped_inv
         arg_type(GH_FIELD,    GH_REAL,    GH_READ,  W2, STENCIL(CROSS)),        & ! u_normalisation
         arg_type(GH_FIELD,    GH_REAL,    GH_READ,  W2, STENCIL(CROSS)),        & ! w2_mask
         arg_type(GH_OPERATOR, GH_REAL,    GH_READ,  W2, W3),                    & ! div_star
         arg_type(GH_OPERATOR, GH_REAL,    GH_READ,  W3, W3),                    & ! m3_exner_star
         arg_type(GH_OPERATOR, GH_REAL,    GH_READ,  W3, W2),                    & ! q32_rho
         arg_type(GH_OPERATOR, GH_REAL,    GH_READ,  W3, W2),                    & ! q32_theta
         arg_type(GH_FIELD,    GH_REAL,    GH_READ,  ANY_DISCONTINUOUS_SPACE_1), & ! neighbours
         arg_type(GH_SCALAR,   GH_REAL,    GH_READ),                             & ! tau_u*dt*cp
         arg_type(GH_SCALAR,   GH_REAL,    GH_READ),                             & ! tau_r*dt
         arg_type(GH_SCALAR,   GH_REAL,    GH_READ)                              & ! tau_t*dt
         /)
    integer :: operates_on = CELL_COLUMN
  contains
    procedure, nopass :: elim_helmholtz_operator_cells_code
  end type

  !---------------------------------------------------------------------------
  ! Contained functions/subroutines
  !---------------------------------------------------------------------------
  public :: elim_helmholtz_operator_cells_code

contains

!> @brief Compute the coefficients of the Helmholtz operator, stored in a
!!        sequence of W3 fields: helm_X where X is the compass direction
!!        or vertical level that component applies to.
!> @param[in]      cell            Horizontal cell index
!> @param[in]      nlayers         Number of layers
!> @param[in,out]  helm_c          Diagonal entry to Helmholtz matrix
!> @param[in,out]  helm_n          North (j+1) entry to Helmholtz matrix
!> @param[in,out]  helm_e          East (i+1) entry to Helmholtz matrix
!> @param[in,out]  helm_s          South (j-1) entry to Helmholtz matrix
!> @param[in,out]  helm_w          West (i-1) entry to Helmholtz matrix
!> @param[in,out]  helm_u          Upper (k+1) entry to Helmholtz matrix
!> @param[in,out]  helm_uu         2nd upper (k+2) entry to Helmholtz matrix
!> @param[in,out]  helm_d          Lower (k-1) entry to Helmholtz matrix
!> @param[in,out]  helm_dd         2nd lower (k-2) entry to Helmholtz matrix
!> @param[in]      hb_lumped_inv   Lumped inverse of the HB (mass matrix + buoyancy)
!!                                term
!> @param[in]      hb_size         Number of cells in the stencil of hb_lumped_inv
!> @param[in]      hb_map          Stencil dofmap of hb_lumped_inv
!> @param[in]      u_normalisation Normalisation used for the velocity equation
!> @param[in]      un_size         Number of cells in the stencil of u_normalisation
!> @param[in]      un_map          Stencil dofmap of u_normalisation
!> @param[in]      w2_mask         LAM mask for W2 space
!> @param[in]      mask_size       Number of cells in the stencil of w2_mask
!> @param[in]      mask_map        Stencil dofmap of w2_mask
!> @param[in]      ncell_3d_1      Total number of cells for div_star
!> @param[in]      div_star        Weighted transpose of the divergence operator
!> @param[in]      ncell_3d_2      Total number of cells for m3_exner_star
!> @param[in]      m3_exner_star   Weighted W3 mass matrix
!> @param[in]      ncell_3d_3      Total number of cells for q32_rho
!> @param[in]      q32_rho         Projection operator from W2 to W3, from the
!!                                elimination of density
!> @param[in]      ncell_3d_4      Total number of cells for q32_theta
!> @param[in]      q32_theta       Projection operator from W2 to W3, from the
!!                                elimination of potential temperature
!> @param[in]      neighbours      The cells to the west, south, east and north,
!!                                or 0 where there is none
!> @param[in]      tau_u_dt_cp     Off-centring weight tau_u multiplied by the
!!                                timestep and cp
!> @param[in]      tau_r_dt        Off-centring weight tau_r multiplied by the timestep
!> @param[in]      tau_t_dt        Off-centring weight tau_t multiplied by the timestep
!> @param[in]      ndf_w3          Number of dofs per cell for the pressure space
!> @param[in]      undf_w3         Number of unique dofs for the pressure space
!> @param[in]      map_w3          Dofmap for the pressure space
!> @param[in]      ndf_w2          Number of dofs per cell for the velocity space
!> @param[in]      undf_w2         Number of unique dofs for the velocity space
!> @param[in]      map_w2          Dofmap for the velocity space
!> @param[in]      ndf_nb          Number of dofs per cell for the neighbours
!> @param[in]      undf_nb         Number of unique dofs for the neighbours
!> @param[in]      map_nb          Dofmap for the neighbours
subroutine elim_helmholtz_operator_cells_code( &
    cell, nlayers, helm_c, helm_n, helm_e, helm_s, helm_w, helm_u, helm_uu,  &
    helm_d, helm_dd, hb_lumped_inv, hb_size, hb_map, u_normalisation,        &
    un_size, un_map, w2_mask, mask_size, mask_map, ncell_3d_1, div_star,     &
    ncell_3d_2, m3_exner_star, ncell_3d_3, q32_rho, ncell_3d_4, q32_theta,   &
    neighbours, tau_u_dt_cp, tau_r_dt, tau_t_dt, ndf_w3, undf_w3, map_w3,    &
    ndf_w2, undf_w2, map_w2, ndf_nb, undf_nb, map_nb )

  implicit none

  ! Arguments
  integer(kind=i_def), intent(in) :: cell, nlayers
  integer(kind=i_def), intent(in) :: ncell_3d_1
  integer(kind=i_def), intent(in) :: ncell_3d_2
  integer(kind=i_def), intent(in) :: ncell_3d_3
  integer(kind=i_def), intent(in) :: ncell_3d_4
  integer(kind=i_def), intent(in) :: ndf_w3, undf_w3
  integer(kind=i_def), intent(in) :: ndf_w2, undf_w2
  integer(kind=i_def), intent(in) :: ndf_nb, undf_nb
  integer(kind=i_def), intent(in) :: map_w3(ndf_w3)
  integer(kind=i_def), intent(in) :: map_w2(ndf_w2)
  integer(kind=i_def), intent(in) :: map_nb(ndf_nb)
  integer(kind=i_def), intent(in) :: hb_size, un_size, mask_size
  integer(kind=i_def), intent(in) :: hb_map(ndf_w2,hb_size)
  integer(kind=i_def), intent(in) :: un_map(ndf_w2,un_size)
  integer(kind=i_def), intent(in) :: mask_map(ndf_w2,mask_size)

  real(kind=r_solver), intent(inout) :: helm_c(undf_w3)
  real(kind=r_solver), intent(inout) :: helm_n(undf_w3)
  real(kind=r_solver), intent(inout) :: helm_e(undf_w3)
  real(kind=r_solver), intent(inout) :: helm_s(undf_w3)
  real(kind=r_solver), intent(inout) :: helm_w(undf_w3)
  real(kind=r_solver), intent(inout) :: helm_u(undf_w3)
  real(kind=r_solver), intent(inout) :: helm_uu(undf_w3)
  real(kind=r_solver), intent(inout) :: helm_d(undf_w3)
  real(kind=r_solver), intent(inout) :: helm_dd(undf_w3)
  real(kind=r_solver), intent(in)    :: hb_lumped_inv(undf_w2)
  real(kind=r_solver), intent(in)    :: u_normalisation(undf_w2)
  real(kind=r_solver), intent(in)    :: w2_mask(undf_w2)
  real(kind=r_solver), intent(in)    :: neighbours(undf_nb)
  real(kind=r_solver), intent(in)    :: div_star(ncell_3d_1,ndf_w2,ndf_w3)
  real(kind=r_solver), intent(in)    :: m3_exner_star(ncell_3d_2,ndf_w3,ndf_w3)
  real(kind=r_solver), intent(in)    :: q32_rho(ncell_3d_3,ndf_w3,ndf_w2)
  real(kind=r_solver), intent(in)    :: q32_theta(ncell_3d_4,ndf_w3,ndf_w2)
  real(kind=r_solver), intent(in)    :: tau_u_dt_cp
  real(kind=r_solver), intent(in)    :: tau_r_dt
  real(kind=r_solver), intent(in)    :: tau_t_dt

  ! Internal variables
  integer(kind=i_def), parameter :: nfaces_h = 4
  integer(kind=i_def), parameter :: stencil_size = 1 + nfaces_h
  integer(kind=i_def)            :: cell_stencil(stencil_size)
  integer(kind=i_def)            :: i

  ! The cell itself and then its neighbours
  cell_stencil(1) = cell
  do i = 1, nfaces_h
    cell_stencil(i+1) = nint( neighbours(map_nb(1)+i-1), i_def )
  end do

  call elim_helmholtz_operator_code( &
      stencil_size, cell_stencil, nlayers, helm_c, helm_n, helm_e, helm_s,   &
      helm_w, helm_u, helm_uu, helm_d, helm_dd, hb_lumped_inv, hb_size,      &
      hb_map, u_normalisation, ncell_3d_1, div_star, ncell_3d_2,             &
      m3_exner_star, ncell_3d_3, q32_rho, ncell_3d_4, q32_theta, w2_mask,    &
      tau_u_dt_cp, tau_r_dt, tau_t_dt, ndf_w3, undf_w3, map_w3, ndf_w2,      &
      undf_w2, map_w2 )

end subroutine elim_helmholtz_operator_cells_code

end module elim_helmholtz_operator_cells_kernel_mod
