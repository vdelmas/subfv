module gcl_test_cube
  use precision_module
  use mesh_module
  implicit none

contains

  subroutine gcl_error_test_cube(mesh, n, list_error_per_step, error_all_steps)
    implicit none
    type(mesh_type), intent(inout) :: mesh
    integer(kind=ENTIER), intent(in) :: n
    integer(kind=ENTIER), intent(inout) :: list_error_per_step(n), error_all_steps

    integer(kind=ENTIER) :: list_mobile_nodes(4)
    real(kind=DOUBLE) :: nodes_velocities(3,8)
    real(kind=DOUBLE) :: t, dt
    real(kind=DOUBLE) :: list_volumes(n+1) ! list of the volume at each time step
    real(kind=DOUBLE) :: list_sum_over_nodes_area_subfaces_old(n), list_sum_over_nodes_area_conservative_subfaces_n(n), list_sum_over_nodes_area_conservative_subfaces_simpson(n) ! list of the sum of the dot product between nodes velocities and corner vectors at each time step
    integer(kind=ENTIER) :: i

    call check_if_mesh_is_cube(mesh)

    call find_mobile_nodes(mesh, list_mobile_nodes)

    t = 0
    dt = 1._DOUBLE/real(n,DOUBLE)

    list_volumes(1)= mesh%elem(1)%volume_gcl

    do i = 1, n
      call compute_nodes_velocities(mesh, t, dt, list_mobile_nodes, nodes_velocities)
      call compute_area_subfaces_old(mesh, list_sum_over_nodes_area_subfaces_old(i))
      call compute_area_conservative_subfaces_n(mesh, list_sum_over_nodes_area_conservative_subfaces_n(i))
      call compute_area_conservative_subfaces_simpson(mesh, list_sum_over_nodes_area_conservative_subfaces_simpson(i))
      
      call compute_list_sum_over_nodes(nodes_velocities, list_sum_over_nodes_area_subfaces_old(i))
      call compute_list_sum_over_nodes(nodes_velocities, list_sum_over_nodes_area_conservative_subfaces_n(i))
      call compute_list_sum_over_nodes(nodes_velocities, list_sum_over_nodes_area_conservative_subfaces_simpson(i))

      call move_mobile_nodes(mesh, dt, nodes_velocities)
      call compute_geometry_mesh(mesh, .true., .false.)
      list_volumes(i+1)= mesh%elem(1)%volume_gcl
    end do

    call compite_errors_L1(list_volumes, list_sum_over_nodes_area_subfaces_old, list_sum_over_nodes_area_conservative_subfaces_n, list_sum_over_nodes_area_conservative_subfaces_simpson)
    call compite_errors_L2(list_volumes, list_sum_over_nodes_area_subfaces_old, list_sum_over_nodes_area_conservative_subfaces_n, list_sum_over_nodes_area_conservative_subfaces_simpson)
    call compite_errors_Linf(list_volumes, list_sum_over_nodes_area_subfaces_old, list_sum_over_nodes_area_conservative_subfaces_n, list_sum_over_nodes_area_conservative_subfaces_simpson)
  end subroutine gcl_error_test_cube

end module gcl_test_cube