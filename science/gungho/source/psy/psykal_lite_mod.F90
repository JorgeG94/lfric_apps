!-----------------------------------------------------------------------------
! Copyright (c) 2017,  Met Office, on behalf of HMSO and Queen's Printer
! For further details please refer to the file LICENCE.original which you
! should have received as part of this distribution.
! Some of the content of this file has been produced with the assistance of
! Met Office GitHub Copilot Enterprise.
!-----------------------------------------------------------------------------
!
!-------------------------------------------------------------------------------

!> @brief Provides an implementation of the PSy layer

!> @details Contains hand-rolled versions of the PSy layer that can be used for
!> simple testing and development of the scientific code

module psykal_lite_mod

  use field_mod,                    only : field_type, field_proxy_type
  use r_tran_field_mod,             only : r_tran_field_type, r_tran_field_proxy_type
  use integer_field_mod,            only : integer_field_type, integer_field_proxy_type
  use scalar_mod,                   only : scalar_type
  use operator_mod,                 only : operator_type, operator_proxy_type,                   &
                                           r_solver_operator_type, r_solver_operator_proxy_type, &
                                           r_tran_operator_type, r_tran_operator_proxy_type
  use constants_mod,                only : r_def, i_def, r_double, r_solver, r_tran, l_def, cache_block
  use, intrinsic :: iso_fortran_env, only: real32, real64
  use mesh_mod,                     only : mesh_type
  use function_space_mod,           only : BASIS, DIFF_BASIS

  use quadrature_xyoz_mod,          only : quadrature_xyoz_type, &
                                           quadrature_xyoz_proxy_type
  use quadrature_face_mod,          only : quadrature_face_type, &
                                           quadrature_face_proxy_type
  use r_solver_field_mod,           only : r_solver_field_type, &
                                           r_solver_field_proxy_type

  implicit none
  public

contains

!> Non pointwise Kernels

!-------------------------------------------------------------------------------
  subroutine invoke_compute_dof_level_kernel(level)

  use sci_compute_dof_level_kernel_mod, only: compute_dof_level_code
  use mesh_mod,                     only: mesh_type
  implicit none

  type(field_type), intent(inout) :: level
  type(field_proxy_type) :: l_p
  integer :: cell, ndf, undf
  real(kind=r_def), pointer :: nodes(:,:) => null()
  integer, pointer :: map(:) => null()
  type(mesh_type), pointer :: mesh => null()
  l_p = level%get_proxy()
  undf = l_p%vspace%get_undf()
  ndf  = l_p%vspace%get_ndf()
  nodes => l_p%vspace%get_nodes( )

  mesh => l_p%vspace%get_mesh()
  ! This loop runs on the CPU
  call l_p%update_host()
  do cell = 1,mesh%get_last_halo_cell(1)
    map => l_p%vspace%get_cell_dofmap(cell)
    call compute_dof_level_code(l_p%vspace%get_nlayers(),                 &
                                l_p%data,                                 &
                                ndf,                                      &
                                undf,                                     &
                                map,                                      &
                                nodes                                     &
                               )
  end do
  call l_p%update_device()
  call l_p%set_dirty()

  end subroutine invoke_compute_dof_level_kernel

  !> @brief Fills a field with the numbers of the cells next to each cell
  !> @param[in] neighbours  Field on a 2D mesh with a value for each side
  !> @param[in] mesh        The mesh, or its 2D version: the numbers are the same
  subroutine invoke_cell_neighbours(neighbours, mesh)

    implicit none

    type(r_solver_field_type), intent(in) :: neighbours
    type(mesh_type),           intent(in) :: mesh

    type(r_solver_field_proxy_type) :: neighbours_proxy
    integer(kind=i_def), pointer    :: map(:,:)
    integer(kind=i_def)             :: cell, side, nsides

    neighbours_proxy = neighbours%get_proxy()
    map => neighbours_proxy%vspace%get_whole_dofmap()
    nsides = neighbours_proxy%vspace%get_ndata()

    ! This loop runs on the CPU
    call neighbours_proxy%update_host()
    do cell = 1, mesh%get_last_edge_cell()
      do side = 1, nsides
        neighbours_proxy%data(map(1,cell)+side-1) = &
            real( mesh%get_cell_next(side, cell), r_solver )
      end do
    end do
    call neighbours_proxy%update_device()

    call neighbours_proxy%set_dirty()

  end subroutine invoke_cell_neighbours

!-------------------------------------------------------------------------------
!> Routine to perform higher-order reconstruction of a field on a fine mesh to
!! a coarse mesh. There is a field in this kernel that requires both a mesh
!! argument and a stencil argument, and PSyclone currently does not support
!! this. The issue to address this is #1983
  subroutine invoke_prolong_scalar_linear_kernel_type(target_field, source_field, stencil_extent)

    use sci_prolong_scalar_linear_kernel_mod, only: prolong_scalar_linear_kernel_code
    use mesh_map_mod,                     only: mesh_map_type
    use mesh_mod,                         only: mesh_type
    use stencil_dofmap_mod,               only: STENCIL_CROSS
    use stencil_dofmap_mod,               only: stencil_dofmap_type

    implicit none

    type(field_type),    intent(in) :: target_field, source_field
    integer(kind=i_def), intent(in) :: stencil_extent

    integer(kind=i_def) :: cell
    integer(kind=i_def) :: nlayers
    type(field_proxy_type) :: target_field_proxy, source_field_proxy
    integer(kind=i_def), pointer :: map_adspc1_target_field(:,:) => null(), map_adspc2_source_field(:,:) => null()
    integer(kind=i_def) :: ndf_adspc1_target_field, undf_adspc1_target_field, ndf_adspc2_source_field, undf_adspc2_source_field
    integer(kind=i_def) :: ncell_target_field, ncpc_target_field_source_field_x, ncpc_target_field_source_field_y
    integer(kind=i_def), pointer :: cell_map_source_field(:,:,:) => null()
    type(mesh_map_type), pointer :: mmap_target_field_source_field => null()
    type(mesh_type),     pointer :: mesh_target_field => null()
    type(mesh_type),     pointer :: mesh_source_field => null()
    integer(kind=i_def), pointer :: stencil_size(:) => null()
    integer(kind=i_def), pointer :: stencil_dofmap(:,:,:) => null()
    type(stencil_dofmap_type), pointer :: stencil_map => null()

    !
    ! Initialise field and/or operator proxies
    !
    target_field_proxy = target_field%get_proxy()
    source_field_proxy = source_field%get_proxy()
    !
    ! Initialise number of layers
    !
    nlayers = target_field_proxy%vspace%get_nlayers()
    !
    ! Look-up mesh objects and loop limits for inter-grid kernels
    !
    mesh_target_field => target_field_proxy%vspace%get_mesh()
    mesh_source_field => source_field_proxy%vspace%get_mesh()
    mmap_target_field_source_field => mesh_source_field%get_mesh_map(mesh_target_field)
    cell_map_source_field => mmap_target_field_source_field%get_whole_cell_map()
    ncell_target_field = mesh_target_field%get_last_halo_cell(depth=2)
    ncpc_target_field_source_field_x = mmap_target_field_source_field%get_ntarget_cells_per_source_x()
    ncpc_target_field_source_field_y = mmap_target_field_source_field%get_ntarget_cells_per_source_y()
    !
    ! Initialise stencil dofmaps
    !
    stencil_map => source_field_proxy%vspace%get_stencil_dofmap(STENCIL_CROSS,stencil_extent)
    stencil_dofmap => stencil_map%get_whole_dofmap()
    stencil_size => stencil_map%get_stencil_sizes()
    !
    ! Look-up dofmaps for each function space
    !
    map_adspc1_target_field => target_field_proxy%vspace%get_whole_dofmap()
    map_adspc2_source_field => source_field_proxy%vspace%get_whole_dofmap()
    !
    ! Initialise number of DoFs for adspc1_target_field
    !
    ndf_adspc1_target_field = target_field_proxy%vspace%get_ndf()
    undf_adspc1_target_field = target_field_proxy%vspace%get_undf()
    !
    ! Initialise number of DoFs for adspc2_source_field
    !
    ndf_adspc2_source_field = source_field_proxy%vspace%get_ndf()
    undf_adspc2_source_field = source_field_proxy%vspace%get_undf()
    !
    ! Call kernels and communication routines
    !
    if (source_field_proxy%is_dirty(depth=stencil_extent)) then
      call source_field_proxy%halo_exchange(depth=stencil_extent)
    end if
    !
    ! This loop runs on the CPU
    call target_field_proxy%update_host()
    call source_field_proxy%update_host()
    do cell=1,mesh_source_field%get_last_edge_cell()
      !
      call prolong_scalar_linear_kernel_code(nlayers, cell_map_source_field(:,:,cell), ncpc_target_field_source_field_x, &
&ncpc_target_field_source_field_y, ncell_target_field, target_field_proxy%data, source_field_proxy%data, stencil_size(cell), &
stencil_dofmap(:,:,cell), ndf_adspc1_target_field, &
&undf_adspc1_target_field, map_adspc1_target_field, undf_adspc2_source_field, map_adspc2_source_field(:,cell))
    end do
    call target_field_proxy%update_device()
    !
    ! Set halos dirty/clean for fields modified in the above loop
    !
    call target_field_proxy%set_dirty()
    !
    !
  end subroutine invoke_prolong_scalar_linear_kernel_type

!-------------------------------------------------------------------------------
!> Routine to perform injection of a multidata field on a fine mesh to
!> a coarse mesh. Intermesh kernels cannot currently take in integer arguments,
!> this has been raised as an issue https://github.com/stfc/PSyclone/issues/2504
  subroutine invoke_prolong_multidata_scalar_kernel_type(target_field, source_field, ndata)

    use sci_prolong_multidata_scalar_kernel_mod, only: prolong_multidata_scalar_kernel_code
    use mesh_map_mod,                        only: mesh_map_type
    use mesh_mod,                            only: mesh_type

    implicit none

    type(field_type),    intent(in) :: target_field, source_field
    integer(kind=i_def), intent(in) :: ndata

    integer(kind=i_def) :: cell
    integer(kind=i_def) :: nlayers
    type(field_proxy_type) :: target_field_proxy, source_field_proxy
    integer(kind=i_def), pointer :: map_adspc1_target_field(:,:) => null(), map_adspc2_source_field(:,:) => null()
    integer(kind=i_def) :: ndf_adspc1_target_field, undf_adspc1_target_field, ndf_adspc2_source_field, undf_adspc2_source_field
    integer(kind=i_def) :: ncell_target_field, ncpc_target_field_source_field_x, ncpc_target_field_source_field_y
    integer(kind=i_def), pointer :: cell_map_source_field(:,:,:) => null()
    type(mesh_map_type), pointer :: mmap_target_field_source_field => null()
    type(mesh_type),     pointer :: mesh_target_field => null()
    type(mesh_type),     pointer :: mesh_source_field => null()

    !
    ! Initialise field and/or operator proxies
    !
    target_field_proxy = target_field%get_proxy()
    source_field_proxy = source_field%get_proxy()
    !
    ! Initialise number of layers
    !
    nlayers = target_field_proxy%vspace%get_nlayers()
    !
    ! Look-up mesh objects and loop limits for inter-grid kernels
    !
    mesh_target_field => target_field_proxy%vspace%get_mesh()
    mesh_source_field => source_field_proxy%vspace%get_mesh()
    mmap_target_field_source_field => mesh_source_field%get_mesh_map(mesh_target_field)
    cell_map_source_field => mmap_target_field_source_field%get_whole_cell_map()
    ncell_target_field = mesh_target_field%get_last_halo_cell(depth=2)
    ncpc_target_field_source_field_x = mmap_target_field_source_field%get_ntarget_cells_per_source_x()
    ncpc_target_field_source_field_y = mmap_target_field_source_field%get_ntarget_cells_per_source_y()
    !
    ! Look-up dofmaps for each function space
    !
    map_adspc1_target_field => target_field_proxy%vspace%get_whole_dofmap()
    map_adspc2_source_field => source_field_proxy%vspace%get_whole_dofmap()
    !
    ! Initialise number of doFs for adspc1_target_field
    !
    ndf_adspc1_target_field = target_field_proxy%vspace%get_ndf()
    undf_adspc1_target_field = target_field_proxy%vspace%get_undf()
    !
    ! Initialise number of doFs for adspc2_source_field
    !
    ndf_adspc2_source_field = source_field_proxy%vspace%get_ndf()
    undf_adspc2_source_field = source_field_proxy%vspace%get_undf()
    !
    ! call kernels and communication routines
    !
    ! if (source_field_proxy%is_dirty(depth=1)) then
    !   call source_field_proxy%halo_exchange(depth=1)
    ! end if
    !
    ! This loop runs on the CPU
    call target_field_proxy%update_host()
    call source_field_proxy%update_host()
    do cell=1,mesh_source_field%get_last_edge_cell()
      !
      call prolong_multidata_scalar_kernel_code(nlayers, cell_map_source_field(:,:,cell), ncpc_target_field_source_field_x, &
&ncpc_target_field_source_field_y, ncell_target_field, &
&target_field_proxy%data, source_field_proxy%data, ndata, ndf_adspc1_target_field, &
&undf_adspc1_target_field, map_adspc1_target_field, undf_adspc2_source_field, map_adspc2_source_field(:,cell))
    end do
    call target_field_proxy%update_device()
    !
    ! Set halos dirty/clean for fields modified in the above loop
    !
    call target_field_proxy%set_dirty()
    !
    !
  end subroutine invoke_prolong_multidata_scalar_kernel_type

!==============================================================================

!-------------------------------------------------------------------------------
!> Routine to perform averaging of a multidata field on a coarse mesh to
!> a fine mesh. Intermesh kernels cannot currently take in integer arguments,
!> this has been raised as an issue https://github.com/stfc/PSyclone/issues/2504
  subroutine invoke_restrict_multidata_scalar_kernel_type(target_field, source_field, ndata)
    use sci_restrict_multidata_scalar_kernel_mod, only: restrict_multidata_scalar_kernel_code
    use mesh_map_mod, only: mesh_map_type
    use mesh_mod, only: mesh_type
    type(field_type),    intent(in) :: target_field, source_field
    integer(kind=i_def), intent(in) :: ndata
    integer(kind=i_def) :: cell
    integer(kind=i_def) :: loop0_start, loop0_stop
    integer(kind=i_def) :: nlayers
    type(field_proxy_type) :: target_field_proxy, source_field_proxy
    integer(kind=i_def), pointer :: map_adspc1_target_field(:,:) => null(), map_adspc2_source_field(:,:) => null()
    integer(kind=i_def) :: ndf_adspc1_target_field, undf_adspc1_target_field, ndf_adspc2_source_field, undf_adspc2_source_field
    integer(kind=i_def) :: ncell_source_field, ncpc_source_field_target_field_x, ncpc_source_field_target_field_y
    integer(kind=i_def), pointer :: cell_map_target_field(:,:,:) => null()
    type(mesh_map_type), pointer :: mmap_source_field_target_field => null()
    integer(kind=i_def) :: max_halo_depth_mesh_target_field
    type(mesh_type), pointer :: mesh_target_field => null()
    integer(kind=i_def) :: max_halo_depth_mesh_source_field
    type(mesh_type), pointer :: mesh_source_field => null()
    !
    ! Initialise field and/or operator proxies
    !
    target_field_proxy = target_field%get_proxy()
    source_field_proxy = source_field%get_proxy()
    !
    ! Initialise number of layers
    !
    nlayers = target_field_proxy%vspace%get_nlayers()
    !
    ! Look-up mesh objects and loop limits for inter-grid kernels
    !
    mesh_source_field => source_field_proxy%vspace%get_mesh()
    max_halo_depth_mesh_source_field = mesh_source_field%get_halo_depth()
    mesh_target_field => target_field_proxy%vspace%get_mesh()
    max_halo_depth_mesh_target_field = mesh_target_field%get_halo_depth()
    mmap_source_field_target_field => mesh_target_field%get_mesh_map(mesh_source_field)
    cell_map_target_field => mmap_source_field_target_field%get_whole_cell_map()
    ncell_source_field = mesh_source_field%get_last_halo_cell(depth=2)
    ncpc_source_field_target_field_x = mmap_source_field_target_field%get_ntarget_cells_per_source_x()
    ncpc_source_field_target_field_y = mmap_source_field_target_field%get_ntarget_cells_per_source_y()
    !
    ! Look-up dofmaps for each function space
    !
    map_adspc1_target_field => target_field_proxy%vspace%get_whole_dofmap()
    map_adspc2_source_field => source_field_proxy%vspace%get_whole_dofmap()
    !
    ! Initialise number of doFs for adspc1_target_field
    !
    ndf_adspc1_target_field = target_field_proxy%vspace%get_ndf()
    undf_adspc1_target_field = target_field_proxy%vspace%get_undf()
    !
    ! Initialise number of doFs for adspc2_source_field
    !
    ndf_adspc2_source_field = source_field_proxy%vspace%get_ndf()
    undf_adspc2_source_field = source_field_proxy%vspace%get_undf()
    !
    ! Set-up all of the loop bounds
    !
    loop0_start = 1
    loop0_stop = mesh_target_field%get_last_edge_cell()
    !
    ! call kernels and communication routines
    !
    ! This loop runs on the CPU
    call target_field_proxy%update_host()
    call source_field_proxy%update_host()
    do cell=loop0_start,loop0_stop
      !
      call restrict_multidata_scalar_kernel_code(nlayers, cell_map_target_field(:,:,cell), ncpc_source_field_target_field_x, &
&ncpc_source_field_target_field_y, ncell_source_field, target_field_proxy%data, &
&source_field_proxy%data, ndata, undf_adspc1_target_field, &
&map_adspc1_target_field(:,cell), ndf_adspc2_source_field, undf_adspc2_source_field, map_adspc2_source_field)
    end do
    call target_field_proxy%update_device()
    !
    ! Set halos dirty/clean for fields modified in the above loop
    !
    call target_field_proxy%set_dirty()
    !
    !
  end subroutine invoke_restrict_multidata_scalar_kernel_type

  !-------------------------------------------------------------------------------
!> Routine to perform higher-order reconstruction of a multidata field on a fine mesh to
!> a coarse mesh. Intermesh kernels cannot currently take in integer arguments,
!> this has been raised as an issue https://github.com/stfc/PSyclone/issues/2504
  subroutine invoke_prolong_multidata_linear_kernel_type(target_field, source_field, source_mask, stencil_extent, ndata)

    use sci_prolong_multidata_linear_kernel_mod, only: prolong_multidata_linear_kernel_code
    use mesh_map_mod,                     only: mesh_map_type
    use mesh_mod,                         only: mesh_type
    use stencil_dofmap_mod,               only: STENCIL_CROSS
    use stencil_dofmap_mod,               only: stencil_dofmap_type

    implicit none

    type(field_type),    intent(in) :: target_field, source_field, source_mask
    integer(kind=i_def), intent(in) :: stencil_extent
    integer(kind=i_def), intent(in) :: ndata

    integer(kind=i_def) :: cell
    integer(kind=i_def) :: nlayers
    type(field_proxy_type) :: target_field_proxy, source_field_proxy, source_mask_proxy
    integer(kind=i_def), pointer :: map_adspc1_target_field(:,:) => null(), map_adspc2_source_field(:,:) => null(), &
                                    map_adspc3_source_mask(:,:) => null()
    integer(kind=i_def) :: ndf_adspc1_target_field, undf_adspc1_target_field, ndf_adspc2_source_field, undf_adspc2_source_field, &
                           ndf_adspc3_source_mask, undf_adspc3_source_mask
    integer(kind=i_def) :: ncell_target_field, ncpc_target_field_source_field_x, ncpc_target_field_source_field_y
    integer(kind=i_def), pointer :: cell_map_source_field(:,:,:) => null()
    type(mesh_map_type), pointer :: mmap_target_field_source_field => null()
    type(mesh_type),     pointer :: mesh_target_field => null()
    type(mesh_type),     pointer :: mesh_source_field => null()
    integer(kind=i_def), pointer :: stencil_size(:) => null()
    integer(kind=i_def), pointer :: stencil_dofmap(:,:,:) => null()
    type(stencil_dofmap_type), pointer :: stencil_map => null()
    integer(kind=i_def), pointer :: stencil_size_mask(:) => null()
    integer(kind=i_def), pointer :: stencil_dofmap_mask(:,:,:) => null()
    type(stencil_dofmap_type), pointer :: stencil_map_mask => null()

    !
    ! Initialise field and/or operator proxies
    !
    target_field_proxy = target_field%get_proxy()
    source_field_proxy = source_field%get_proxy()
    source_mask_proxy = source_mask%get_proxy()
    !
    ! Initialise number of layers
    !
    nlayers = target_field_proxy%vspace%get_nlayers()
    !
    ! Look-up mesh objects and loop limits for inter-grid kernels
    !
    mesh_target_field => target_field_proxy%vspace%get_mesh()
    mesh_source_field => source_field_proxy%vspace%get_mesh()
    mmap_target_field_source_field => mesh_source_field%get_mesh_map(mesh_target_field)
    cell_map_source_field => mmap_target_field_source_field%get_whole_cell_map()
    ncell_target_field = mesh_target_field%get_last_halo_cell(depth=2)
    ncpc_target_field_source_field_x = mmap_target_field_source_field%get_ntarget_cells_per_source_x()
    ncpc_target_field_source_field_y = mmap_target_field_source_field%get_ntarget_cells_per_source_y()
    !
    ! Initialise stencil dofmaps
    !
    stencil_map => source_field_proxy%vspace%get_stencil_dofmap(STENCIL_CROSS,stencil_extent)
    stencil_dofmap => stencil_map%get_whole_dofmap()
    stencil_size => stencil_map%get_stencil_sizes()
    stencil_map_mask => source_mask_proxy%vspace%get_stencil_dofmap(STENCIL_CROSS,stencil_extent)
    stencil_size_mask => stencil_map_mask%get_stencil_sizes()
    stencil_dofmap_mask => stencil_map_mask%get_whole_dofmap()
    !
    ! Look-up dofmaps for each function space
    !
    map_adspc1_target_field => target_field_proxy%vspace%get_whole_dofmap()
    map_adspc2_source_field => source_field_proxy%vspace%get_whole_dofmap()
    map_adspc3_source_mask => source_mask_proxy%vspace%get_whole_dofmap()
    !
    ! Initialise number of doFs for adspc1_target_field
    !
    ndf_adspc1_target_field = target_field_proxy%vspace%get_ndf()
    undf_adspc1_target_field = target_field_proxy%vspace%get_undf()
    !
    ! Initialise number of doFs for adspc2_source_field
    !
    ndf_adspc2_source_field = source_field_proxy%vspace%get_ndf()
    undf_adspc2_source_field = source_field_proxy%vspace%get_undf()
    !
    ! Initialise number of doFs for adspc2_source_field
    !
    ndf_adspc3_source_mask = source_mask_proxy%vspace%get_ndf()
    undf_adspc3_source_mask = source_mask_proxy%vspace%get_undf()
    ! call kernels and communication routines
    !
    if (source_field_proxy%is_dirty(depth=stencil_extent)) then
      call source_field_proxy%halo_exchange(depth=stencil_extent)
    end if
    !
    if (source_mask_proxy%is_dirty(depth=stencil_extent)) then
      call source_mask_proxy%halo_exchange(depth=stencil_extent)
    end if
    !
    ! This loop runs on the CPU
    call target_field_proxy%update_host()
    call source_field_proxy%update_host()
    call source_mask_proxy%update_host()
    do cell=1,mesh_source_field%get_last_edge_cell()
      !
      call prolong_multidata_linear_kernel_code(nlayers, cell_map_source_field(:,:,cell), &
ncpc_target_field_source_field_x, &
&ncpc_target_field_source_field_y, ncell_target_field, target_field_proxy%data, &
source_field_proxy%data, stencil_size(cell), &
stencil_dofmap(:,:,cell), source_mask_proxy%data, &
stencil_size_mask(cell), stencil_dofmap_mask(:,:,cell), &
ndata, ndf_adspc1_target_field, &
&undf_adspc1_target_field, map_adspc1_target_field, undf_adspc2_source_field, &
map_adspc2_source_field(:,cell), ndf_adspc3_source_mask, &
&undf_adspc3_source_mask, map_adspc3_source_mask)
    end do
    call target_field_proxy%update_device()
    !
    ! Set halos dirty/clean for fields modified in the above loop
    !
    call target_field_proxy%set_dirty()
    !
    !
  end subroutine invoke_prolong_multidata_linear_kernel_type

! ============================================================================ !
! NUDGING ROUTINES
! ============================================================================ !
! These kernels use a 1D scalar array, which is not yet fully supported by
! Psyclone. This code can be removed once PSyclone issue #1312 is closed

  subroutine invoke_newtonian_nudging_kernel_type(coarse_increment, coarse_field_in, field_ref, vertical_weights, &
&tropopause_level, min_level, max_level, time_weight, dims_vertical_weights)

    use newtonian_nudging_kernel_mod, only: newtonian_nudging_code
    use mesh_mod, only : mesh_type

    implicit none

    type(field_type), intent(in) :: coarse_increment
    type(field_type), intent(in) :: coarse_field_in
    type(field_type), intent(in) :: field_ref
    type(integer_field_type), intent(in) :: tropopause_level
    integer(kind=i_def), intent(in) :: min_level
    integer(kind=i_def), intent(in) :: max_level
    real(kind=r_def), intent(in) :: time_weight
    integer(kind=i_def), dimension(1), intent(in) :: dims_vertical_weights
    real(kind=r_def), dimension(dims_vertical_weights(1)), intent(in) :: vertical_weights
    integer(kind=i_def) :: cell
    type(mesh_type), pointer :: mesh => null()
    integer(kind=i_def) :: max_halo_depth_mesh
    real(kind=r_def), pointer, dimension(:) :: coarse_increment_data => null()
    real(kind=r_def), pointer, dimension(:) :: coarse_field_in_data => null()
    real(kind=r_def), pointer, dimension(:) :: field_ref_data => null()
    integer(kind=i_def), pointer, dimension(:) :: tropopause_level_data => null()
    integer(kind=i_def) :: nlayers_coarse_increment
    integer(kind=i_def) :: ndf_a1_ce_it
    integer(kind=i_def) :: undf_a1_ce_it
    integer(kind=i_def) :: ndf_a2_te_ll
    integer(kind=i_def) :: undf_a2_te_ll
    integer(kind=i_def), pointer :: map_a1_ce_it(:,:) => null()
    integer(kind=i_def), pointer :: map_a2_te_ll(:,:) => null()
    type(field_proxy_type) :: coarse_increment_proxy
    type(field_proxy_type) :: coarse_field_in_proxy
    type(field_proxy_type) :: field_ref_proxy
    type(integer_field_proxy_type) :: tropopause_level_proxy
    integer(kind=i_def) :: loop0_start
    integer(kind=i_def) :: loop0_stop

    ! Initialise field and/or operator proxies
    coarse_increment_proxy = coarse_increment%get_proxy()
    coarse_increment_data => coarse_increment_proxy%data
    coarse_field_in_proxy = coarse_field_in%get_proxy()
    coarse_field_in_data => coarse_field_in_proxy%data
    field_ref_proxy = field_ref%get_proxy()
    field_ref_data => field_ref_proxy%data
    tropopause_level_proxy = tropopause_level%get_proxy()
    tropopause_level_data => tropopause_level_proxy%data

    ! Initialise number of layers
    nlayers_coarse_increment = coarse_increment_proxy%vspace%get_nlayers()

    ! Create a mesh object
    mesh => coarse_increment_proxy%vspace%get_mesh()
    max_halo_depth_mesh = mesh%get_halo_depth()

    ! Look-up dofmaps for each function space
    map_a1_ce_it => coarse_increment_proxy%vspace%get_whole_dofmap()
    map_a2_te_ll => tropopause_level_proxy%vspace%get_whole_dofmap()

    ! Initialise number of DoFs for a1_ce_it
    ndf_a1_ce_it = coarse_increment_proxy%vspace%get_ndf()
    undf_a1_ce_it = coarse_increment_proxy%vspace%get_undf()

    ! Initialise number of DoFs for a2_te_ll
    ndf_a2_te_ll = tropopause_level_proxy%vspace%get_ndf()
    undf_a2_te_ll = tropopause_level_proxy%vspace%get_undf()

    ! Set-up all of the loop bounds
    loop0_start = 1
    loop0_stop = mesh%get_last_edge_cell()

    ! Call kernels and communication routines
    ! This loop runs on the CPU
    call coarse_increment_proxy%update_host()
    call coarse_field_in_proxy%update_host()
    call field_ref_proxy%update_host()
    call tropopause_level_proxy%update_host()
    do cell = loop0_start, loop0_stop, 1
      call newtonian_nudging_code(nlayers_coarse_increment, coarse_increment_data, coarse_field_in_data, field_ref_data, &
&dims_vertical_weights, vertical_weights, tropopause_level_data, min_level, max_level, time_weight, ndf_a1_ce_it, undf_a1_ce_it, &
&map_a1_ce_it(:,cell), ndf_a2_te_ll, undf_a2_te_ll, map_a2_te_ll(:,cell))
    enddo
    call coarse_increment_proxy%update_device()

    ! Set halos dirty/clean for fields modified in the above loop(s)
    call coarse_increment_proxy%set_dirty()

  end subroutine invoke_newtonian_nudging_kernel_type

  subroutine invoke_convolution_2d_kernel_type(coarse_increment, coarse_field_diff, &
&spectral_stencil_extent, vertical_weights, convolution_weights, &
&tropopause_level, min_level, max_level, time_weight, dims_vertical_weights)

    use convolution_2d_kernel_mod, only: convolution_2d_code
    use mesh_mod, only : mesh_type
    use stencil_dofmap_mod, only : STENCIL_REGION, stencil_dofmap_type

    implicit none

    type(field_type), intent(in) :: coarse_increment
    type(field_type), intent(in) :: coarse_field_diff
    type(field_type), intent(in) :: convolution_weights
    type(integer_field_type), intent(in) :: tropopause_level
    integer(kind=i_def), intent(in) :: min_level
    integer(kind=i_def), intent(in) :: max_level
    real(kind=r_def), intent(in) :: time_weight
    integer(kind=i_def), intent(in) :: spectral_stencil_extent
    integer(kind=i_def), dimension(1), intent(in) :: dims_vertical_weights
    real(kind=r_def), dimension(dims_vertical_weights(1)), intent(in) :: vertical_weights
    integer(kind=i_def) :: cell
    type(mesh_type), pointer :: mesh => null()
    integer(kind=i_def) :: max_halo_depth_mesh
    real(kind=r_def), pointer, dimension(:) :: coarse_increment_data => null()
    real(kind=r_def), pointer, dimension(:) :: coarse_field_diff_data => null()
    real(kind=r_def), pointer, dimension(:) :: convolution_weights_data => null()
    integer(kind=i_def), pointer, dimension(:) :: tropopause_level_data => null()
    integer(kind=i_def) :: nlayers_coarse_increment
    type(stencil_dofmap_type), pointer :: coarse_field_diff_stencil_map => null()
    integer(kind=i_def), pointer, dimension(:,:,:) :: coarse_field_diff_stencil_dofmap => null()
    integer(kind=i_def) :: ndf_a1_ce_it
    integer(kind=i_def) :: undf_a1_ce_it
    integer(kind=i_def) :: ndf_a9_cn_ws
    integer(kind=i_def) :: undf_a9_cn_ws
    integer(kind=i_def) :: ndf_a2_te_ll
    integer(kind=i_def) :: undf_a2_te_ll
    integer(kind=i_def), pointer :: map_a1_ce_it(:,:) => null()
    integer(kind=i_def), pointer :: map_a2_te_ll(:,:) => null()
    integer(kind=i_def), pointer :: map_a9_cn_ws(:,:) => null()
    type(field_proxy_type) :: coarse_increment_proxy
    type(field_proxy_type) :: coarse_field_diff_proxy
    type(field_proxy_type) :: convolution_weights_proxy
    type(integer_field_proxy_type) :: tropopause_level_proxy
    integer(kind=i_def), pointer, dimension(:) :: coarse_field_diff_stencil_size => null()
    integer(kind=i_def) :: loop0_start
    integer(kind=i_def) :: loop0_stop

    ! Initialise field and/or operator proxies
    coarse_increment_proxy = coarse_increment%get_proxy()
    coarse_increment_data => coarse_increment_proxy%data
    coarse_field_diff_proxy = coarse_field_diff%get_proxy()
    coarse_field_diff_data => coarse_field_diff_proxy%data
    convolution_weights_proxy = convolution_weights%get_proxy()
    convolution_weights_data => convolution_weights_proxy%data
    tropopause_level_proxy = tropopause_level%get_proxy()
    tropopause_level_data => tropopause_level_proxy%data

    ! Initialise number of layers
    nlayers_coarse_increment = coarse_increment_proxy%vspace%get_nlayers()

    ! Create a mesh object
    mesh => coarse_increment_proxy%vspace%get_mesh()
    max_halo_depth_mesh = mesh%get_halo_depth()

    ! Initialise stencil dofmaps
    coarse_field_diff_stencil_map => coarse_field_diff_proxy%vspace%get_stencil_dofmap(STENCIL_REGION, spectral_stencil_extent)
    coarse_field_diff_stencil_dofmap => coarse_field_diff_stencil_map%get_whole_dofmap()
    coarse_field_diff_stencil_size => coarse_field_diff_stencil_map%get_stencil_sizes()

    ! Look-up dofmaps for each function space
    map_a1_ce_it => coarse_increment_proxy%vspace%get_whole_dofmap()
    map_a9_cn_ws => convolution_weights_proxy%vspace%get_whole_dofmap()
    map_a2_te_ll => tropopause_level_proxy%vspace%get_whole_dofmap()

    ! Initialise number of DoFs for a1_ce_it
    ndf_a1_ce_it = coarse_increment_proxy%vspace%get_ndf()
    undf_a1_ce_it = coarse_increment_proxy%vspace%get_undf()

    ! Initialise number of DoFs for a9_cn_ws
    ndf_a9_cn_ws = convolution_weights_proxy%vspace%get_ndf()
    undf_a9_cn_ws = convolution_weights_proxy%vspace%get_undf()

    ! Initialise number of DoFs for a2_te_ll
    ndf_a2_te_ll = tropopause_level_proxy%vspace%get_ndf()
    undf_a2_te_ll = tropopause_level_proxy%vspace%get_undf()

    ! Set-up all of the loop bounds
    loop0_start = 1
    loop0_stop = mesh%get_last_edge_cell()

    ! Call kernels and communication routines
    if (coarse_field_diff_proxy%is_dirty(depth=spectral_stencil_extent)) then
      call coarse_field_diff_proxy%halo_exchange(depth=spectral_stencil_extent)
    end if
    ! This loop runs on the CPU
    call coarse_increment_proxy%update_host()
    call coarse_field_diff_proxy%update_host()
    call convolution_weights_proxy%update_host()
    call tropopause_level_proxy%update_host()
    do cell = loop0_start, loop0_stop, 1
      call convolution_2d_code(nlayers_coarse_increment, coarse_increment_data, coarse_field_diff_data, &
&coarse_field_diff_stencil_size(cell), coarse_field_diff_stencil_dofmap(:,:,cell), dims_vertical_weights, vertical_weights, &
&convolution_weights_data, tropopause_level_data, min_level, max_level, time_weight, ndf_a1_ce_it, undf_a1_ce_it, &
&map_a1_ce_it(:,cell), ndf_a9_cn_ws, undf_a9_cn_ws, map_a9_cn_ws(:,cell), ndf_a2_te_ll, undf_a2_te_ll, map_a2_te_ll(:,cell))
    enddo
    call coarse_increment_proxy%update_device()

    ! Set halos dirty/clean for fields modified in the above loop(s)
    call coarse_increment_proxy%set_dirty()

  end subroutine invoke_convolution_2d_kernel_type

end module psykal_lite_mod
