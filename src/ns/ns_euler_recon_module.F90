module ns_euler_recon_module
  use precision_module
  use mesh_module
  use ns_euler_primitives_module
  use mesh_geometry_module, only: elem_length
  use ns_global_data_module, only: limiter_per_variable
  implicit none

contains
  subroutine compute_cell_grad_from_nodal_grad(mesh, sol, grad, all_nodal_grad, method)
    implicit none

    type(mesh_type), intent(in) :: mesh
    real(kind=DOUBLE), dimension(5, mesh%n_elems), intent(in) :: sol
    real(kind=DOUBLE), dimension(3, 5, mesh%n_elems), intent(inout) :: grad
    real(kind=DOUBLE), dimension(3, 5, mesh%n_vert), intent(inout) :: all_nodal_grad
    integer(kind=ENTIER), intent(in) :: method

    integer(kind=ENTIER) :: i

    do i=1, mesh%n_vert
      call compute_nodal_grad(mesh, i, sol, all_nodal_grad(:, :, i))
    end do

    if( method == 0 .or. method == 1 ) then
      grad = 0.0_DOUBLE
    else if( method == 2 ) then
      do i=1, mesh%n_elems
        call compute_cell_grad_method_2(mesh, all_nodal_grad, i, grad(:, :, i))
        call physical_slope_limiter(mesh, sol, i, grad)
        call relaxed_maximum_principle(mesh, sol, i, grad)
      end do
    else if( method == 3 ) then
      do i=1, mesh%n_elems
        call compute_cell_grad_method_3(mesh, all_nodal_grad, i, grad(:, :, i))
        call physical_slope_limiter(mesh, sol, i, grad)
        call relaxed_maximum_principle(mesh, sol, i, grad)
      end do
    else if( method == 4 ) then
      do i=1, mesh%n_elems
        call compute_cell_grad_method_4(mesh, all_nodal_grad, i, grad(:, :, i))
        call physical_slope_limiter(mesh, sol, i, grad)
        call relaxed_maximum_principle(mesh, sol, i, grad)
      end do
    else if( method == 5 ) then
      do i=1, mesh%n_elems
        call compute_cell_grad_method_5(mesh, all_nodal_grad, i, grad(:, :, i))
        call physical_slope_limiter(mesh, sol, i, grad)
        call relaxed_maximum_principle(mesh, sol, i, grad)
      end do
    else if( method == 6 ) then
      do i=1, mesh%n_elems
        call compute_cell_grad_method_6(mesh, all_nodal_grad, i, grad(:, :, i))
        call physical_slope_limiter(mesh, sol, i, grad)
        call relaxed_maximum_principle(mesh, sol, i, grad)
      end do
    else if( method >= 7 .and. method <= 9 ) then
      do i=1, mesh%n_elems
        call compute_cell_grad_normalized_oi(mesh, sol, all_nodal_grad, i, grad(:, :, i), method)
        call physical_slope_limiter(mesh, sol, i, grad)
        call relaxed_maximum_principle(mesh, sol, i, grad)
      end do
    else
      print*, "Method for second order unknown !"
      error stop
    end if
  end subroutine compute_cell_grad_from_nodal_grad

  subroutine relaxed_maximum_principle(mesh, sol, i, grad)
    use mpi
    implicit none

    type(mesh_type), intent(in) :: mesh
    real(kind=DOUBLE), dimension(5, mesh%n_elems), intent(in) :: sol
    integer(kind=ENTIER), intent(in) :: i
    real(kind=DOUBLE), dimension(3, 5, mesh%n_elems), intent(inout) :: grad

    integer(kind=ENTIER) :: j, id_vert, k, id_elem
    real(kind=DOUBLE) :: omega
    real(kind=DOUBLE), dimension(5) :: sol_w, delta_sol_w

    real(kind=DOUBLE) :: rho_min, rho_max, p_min, p_max

    real(kind=DOUBLE), parameter :: tol = 1e-8_DOUBLE

    integer(kind=ENTIER) :: me, mpi_ierr

    if (limiter_per_variable) then
      call relaxed_mp_per_variable(mesh, sol, i, grad); return
    end if
    call MPI_COMM_RANK(MPI_COMM_WORLD, me, mpi_ierr)

    !Compute min max
    rho_min = 1e100_DOUBLE
    rho_max = 0.0_DOUBLE
    p_min = 1e100_DOUBLE
    p_max = 0.0_DOUBLE
    do j=1, mesh%elem(i)%n_vert
      id_vert = mesh%elem(i)%vert(j)
      do k=1, mesh%vert(id_vert)%n_elems_neigh
        id_elem = mesh%vert(id_vert)%elem_neigh(k)
        sol_w = conserv_to_primit(sol(:, id_elem))
        p_min = min(p_min, sol_w(5))
        p_max = max(p_max, sol_w(5))
        rho_min = min(rho_min, sol_w(1))
        rho_max = max(rho_max, sol_w(1))
      end do
    end do

    !Relax
    p_min = (1.0_DOUBLE-1e-2_DOUBLE)*p_min
    rho_min = (1.0_DOUBLE-1e-2_DOUBLE)*rho_min
    p_max = (1.0_DOUBLE+1e-2_DOUBLE)*p_max
    rho_max = (1.0_DOUBLE+1e-2_DOUBLE)*rho_max

    sol_w = conserv_to_primit(sol(:, i))
    omega = 1.0_DOUBLE
    do j=1, mesh%elem(i)%n_vert
      id_vert = mesh%elem(i)%vert(j)
      delta_sol_w = matmul(transpose(grad(:, :, i)), &
        mesh%vert(id_vert)%coord - mesh%elem(i)%coord)
      if( delta_sol_w(1) < 0.0_DOUBLE ) then
        omega = min(omega, &
          max(0.0_DOUBLE, (sol_w(1) - rho_min)/(tol - delta_sol_w(1))))
      else 
        omega = min(omega, &
          max(0.0_DOUBLE, -(sol_w(1) - rho_max)/(tol + delta_sol_w(1))))
      end if
      if( delta_sol_w(5) < 0.0_DOUBLE ) then
        omega = min(omega, &
          max(0.0_DOUBLE, (sol_w(5) - p_min)/(tol - delta_sol_w(5))))
      else
        omega = min(omega, &
          max(0.0_DOUBLE, -(sol_w(5) - p_max)/(tol + delta_sol_w(5))))
      end if
    end do
    grad(:, :, i) = omega * grad(:, :, i)
  end subroutine relaxed_maximum_principle

  subroutine relaxed_mp_per_variable(mesh, sol, i, grad)
    ! Same 1 % relaxed maximum principle, but each primitive variable (rho, u, v, w, p) has its own
    ! bounds and its own factor, instead of one factor set by rho and p for all five gradients.
    implicit none

    type(mesh_type), intent(in) :: mesh
    real(kind=DOUBLE), dimension(5, mesh%n_elems), intent(in) :: sol
    integer(kind=ENTIER), intent(in) :: i
    real(kind=DOUBLE), dimension(3, 5, mesh%n_elems), intent(inout) :: grad

    integer(kind=ENTIER) :: j, k, id_vert, var
    real(kind=DOUBLE), dimension(5) :: wmin, wmax, sol_w, w_k, dw, omega
    real(kind=DOUBLE) :: vm
    real(kind=DOUBLE), parameter :: tol = 1e-8_DOUBLE, relax = 1e-2_DOUBLE

    wmin = 1e100_DOUBLE; wmax = -1e100_DOUBLE; vm = 0.0_DOUBLE
    do j=1, mesh%elem(i)%n_vert
      id_vert = mesh%elem(i)%vert(j)
      do k=1, mesh%vert(id_vert)%n_elems_neigh
        w_k = conserv_to_primit(sol(:, mesh%vert(id_vert)%elem_neigh(k)))
        wmin = min(wmin, w_k); wmax = max(wmax, w_k); vm = max(vm, norm2(w_k(2:4)))
      end do
    end do
    ! relaxation: 1 % of the value for rho and p, 1 % of the largest |V| for u, v, w
    wmin(1) = (1.0_DOUBLE - relax)*wmin(1); wmax(1) = (1.0_DOUBLE + relax)*wmax(1)
    wmin(5) = (1.0_DOUBLE - relax)*wmin(5); wmax(5) = (1.0_DOUBLE + relax)*wmax(5)
    wmin(2:4) = wmin(2:4) - relax*vm; wmax(2:4) = wmax(2:4) + relax*vm

    sol_w = conserv_to_primit(sol(:, i)); omega = 1.0_DOUBLE
    do j=1, mesh%elem(i)%n_vert
      id_vert = mesh%elem(i)%vert(j)
      dw = matmul(transpose(grad(:, :, i)), mesh%vert(id_vert)%coord - mesh%elem(i)%coord)
      do var=1, 5
        if (dw(var) < 0.0_DOUBLE) then
          omega(var) = min(omega(var), max(0.0_DOUBLE, (sol_w(var) - wmin(var))/(tol - dw(var))))
        else
          omega(var) = min(omega(var), max(0.0_DOUBLE, (wmax(var) - sol_w(var))/(tol + dw(var))))
        end if
      end do
    end do
    do var=1, 5
      grad(:, var, i) = omega(var)*grad(:, var, i)
    end do
  end subroutine relaxed_mp_per_variable

  subroutine physical_slope_limiter(mesh, sol, i, grad)
    use mpi
    implicit none

    type(mesh_type), intent(in) :: mesh
    real(kind=DOUBLE), dimension(5, mesh%n_elems), intent(in) :: sol
    integer(kind=ENTIER), intent(in) :: i
    real(kind=DOUBLE), dimension(3, 5, mesh%n_elems), intent(inout) :: grad

    integer(kind=ENTIER) :: j, id_vert
    real(kind=DOUBLE) :: omega
    real(kind=DOUBLE), dimension(5) :: sol_w, delta_sol_w

    real(kind=DOUBLE), parameter :: tol = 1e-8_DOUBLE

    integer(kind=ENTIER) :: me, mpi_ierr

    call MPI_COMM_RANK(MPI_COMM_WORLD, me, mpi_ierr)

    sol_w = conserv_to_primit(sol(:, i))
    omega = 1.0_DOUBLE
    do j=1, mesh%elem(i)%n_vert
      id_vert = mesh%elem(i)%vert(j)
      delta_sol_w = matmul(transpose(grad(:, :, i)), &
        mesh%vert(id_vert)%coord - mesh%elem(i)%coord)
      if( delta_sol_w(1) < 0.0_DOUBLE ) then
        omega = min(omega, &
          max(0.0_DOUBLE, sol_w(1)/(tol - delta_sol_w(1))))
      end if
      if( delta_sol_w(5) < 0.0_DOUBLE ) then
        omega = min(omega, &
          max(0.0_DOUBLE, sol_w(5)/(tol - delta_sol_w(5))))
      end if
    end do
    grad(:, :, i) = omega * grad(:, :, i)
  end subroutine physical_slope_limiter

  subroutine compute_cell_grad_method_2(mesh, all_nodal_grad, id_elem, grad)
    implicit none

    type(mesh_type), intent(in) :: mesh
    real(kind=DOUBLE), dimension(3, 5, mesh%n_vert), intent(in) :: all_nodal_grad
    integer(kind=ENTIER), intent(in) :: id_elem
    real(kind=DOUBLE), dimension(3, 5), intent(inout) :: grad

    integer(kind=ENTIER) :: j, id_vert
    real(kind=DOUBLE) :: dual_vol_sum

    grad(:, :) = 0.0_DOUBLE
    dual_vol_sum = 0.0_DOUBLE
    do j=1, mesh%elem(id_elem)%n_vert
      id_vert = mesh%elem(id_elem)%vert(j)
      grad(:, :) = grad(:, :) &
        + mesh%vert(id_vert)%volume*all_nodal_grad(:, :, id_vert)
      dual_vol_sum = dual_vol_sum &
        + mesh%vert(id_vert)%volume
    end do
    grad = grad/dual_vol_sum
  end subroutine compute_cell_grad_method_2

  subroutine compute_cell_grad_method_3(mesh, all_nodal_grad, id_elem, grad)
    implicit none

    type(mesh_type), intent(in) :: mesh
    real(kind=DOUBLE), dimension(3, 5, mesh%n_vert), intent(in) :: all_nodal_grad
    integer(kind=ENTIER), intent(in) :: id_elem
    real(kind=DOUBLE), dimension(3, 5), intent(inout) :: grad

    integer(kind=ENTIER) :: j, id_vert, var

    id_vert = mesh%elem(id_elem)%vert(1)
    grad(:, :) = all_nodal_grad(:, :, id_vert)
    do j=2, mesh%elem(id_elem)%n_vert
      id_vert = mesh%elem(id_elem)%vert(j)
      do var=1, 5
        if(OI(all_nodal_grad(:, var, id_vert)) < OI(grad(:, var))) then
          grad(:, var) = all_nodal_grad(:, var, id_vert)
        end if
      end do
    end do
  end subroutine compute_cell_grad_method_3

  subroutine compute_cell_grad_method_4(mesh, all_nodal_grad, id_elem, grad)
    implicit none

    type(mesh_type), intent(in) :: mesh
    real(kind=DOUBLE), dimension(3, 5, mesh%n_vert), intent(in) :: all_nodal_grad
    integer(kind=ENTIER), intent(in) :: id_elem
    real(kind=DOUBLE), dimension(3, 5), intent(inout) :: grad

    ! eps scales with the local cell length (was a fixed 1e-3)
    real(kind=DOUBLE) :: eps

    integer(kind=ENTIER) :: j, id_vert, var
    real(kind=DOUBLE), dimension(5) :: weight_sum

    eps = elem_length(mesh, id_elem)**2

    !Non-linear combination with alpha=1
    grad(:, :) = 0.0_DOUBLE
    weight_sum(:) = 0.0_DOUBLE
    do j=1, mesh%elem(id_elem)%n_vert
      id_vert = mesh%elem(id_elem)%vert(j)
      do var=1, 5
        grad(:, var) = grad(:, var) &
          + mesh%vert(id_vert)%volume/(eps+OI(all_nodal_grad(:, var, id_vert))) &
          * all_nodal_grad(:, var, id_vert)
        weight_sum(var) = weight_sum(var) &
          + mesh%vert(id_vert)%volume/(eps+OI(all_nodal_grad(:, var, id_vert)))
      end do
    end do

    do var=1, 5
      grad(:, var) = grad(:, var)/weight_sum(var)
    end do
  end subroutine compute_cell_grad_method_4

  subroutine compute_cell_grad_method_5(mesh, all_nodal_grad, id_elem, grad)
    implicit none

    type(mesh_type), intent(in) :: mesh
    real(kind=DOUBLE), dimension(3, 5, mesh%n_vert), intent(in) :: all_nodal_grad
    integer(kind=ENTIER), intent(in) :: id_elem
    real(kind=DOUBLE), dimension(3, 5), intent(inout) :: grad

    ! eps scales with the local cell length (was a fixed 1e-3)
    real(kind=DOUBLE) :: eps

    integer(kind=ENTIER) :: j, id_vert, var
    real(kind=DOUBLE), dimension(5) :: weight_sum

    eps = elem_length(mesh, id_elem)**2

    !Non-linear combination with alpha=1
    grad(:, :) = 0.0_DOUBLE
    weight_sum(:) = 0.0_DOUBLE
    do j=1, mesh%elem(id_elem)%n_vert
      id_vert = mesh%elem(id_elem)%vert(j)
      do var=1, 5
        grad(:, var) = grad(:, var) &
          + mesh%vert(id_vert)%volume/(eps+OI(all_nodal_grad(:, var, id_vert)))**2 &
          * all_nodal_grad(:, var, id_vert)
        weight_sum(var) = weight_sum(var) &
          + mesh%vert(id_vert)%volume/(eps+OI(all_nodal_grad(:, var, id_vert)))**2
      end do
    end do

    do var=1, 5
      grad(:, var) = grad(:, var)/weight_sum(var)
    end do
  end subroutine compute_cell_grad_method_5

  subroutine compute_cell_grad_method_6(mesh, all_nodal_grad, id_elem, grad)
    implicit none

    type(mesh_type), intent(in) :: mesh
    real(kind=DOUBLE), dimension(3, 5, mesh%n_vert), intent(in) :: all_nodal_grad
    integer(kind=ENTIER), intent(in) :: id_elem
    real(kind=DOUBLE), dimension(3, 5), intent(inout) :: grad

    ! eps scales with the local cell length (was a fixed 1e-3)
    real(kind=DOUBLE) :: eps

    integer(kind=ENTIER) :: j, id_vert, var
    real(kind=DOUBLE), dimension(5) :: weight_sum
    real(kind=DOUBLE) :: central_weight_sum
    real(kind=DOUBLE), dimension(3, 5) :: central_grad

    eps = elem_length(mesh, id_elem)**2

    !Non-linear combination with alpha=1
    grad(:, :) = 0.0_DOUBLE
    weight_sum(:) = 0.0_DOUBLE
    central_grad(:, :) = 0.0_DOUBLE
    central_weight_sum = 0.0_DOUBLE
    do j=1, mesh%elem(id_elem)%n_vert
      id_vert = mesh%elem(id_elem)%vert(j)
      do var=1, 5
        grad(:, var) = grad(:, var) &
          + mesh%vert(id_vert)%volume/(eps+OI(all_nodal_grad(:, var, id_vert)))**2 &
          * all_nodal_grad(:, var, id_vert)
        weight_sum(var) = weight_sum(var) &
          + mesh%vert(id_vert)%volume/(eps+OI(all_nodal_grad(:, var, id_vert)))**2
      end do
      central_grad(:, :) = central_grad(:, :) &
        + mesh%vert(id_vert)%volume*all_nodal_grad(:, :, id_vert)
      central_weight_sum = central_weight_sum &
        + mesh%vert(id_vert)%volume
    end do

    central_grad = central_grad/central_weight_sum
    ! central weight per variable (OI(central_grad(:, :)) only read grad rho)
    do var=1, 5
      grad(:, var) = grad(:, var) &
        + central_weight_sum/(eps+OI(central_grad(:, var)))**2 &
        * central_grad(:, var)
      weight_sum(var) = weight_sum(var) &
        + central_weight_sum/(eps+OI(central_grad(:, var)))**2
    end do

    do var=1, 5
      grad(:, var) = grad(:, var)/weight_sum(var)
    end do
  end subroutine compute_cell_grad_method_6

  ! Methods 7, 8, 9 = 4, 5, 6 with a dimensionless OI: variation of the candidate across the cell
  ! over the local scale of the variable (rho, sqrt(|u|^2 + c^2), p)
  subroutine compute_cell_grad_normalized_oi(mesh, sol, all_nodal_grad, id_elem, grad, method)
    use ns_global_data_module, only: gamma
    implicit none

    type(mesh_type), intent(in) :: mesh
    real(kind=DOUBLE), dimension(5, mesh%n_elems), intent(in) :: sol
    real(kind=DOUBLE), dimension(3, 5, mesh%n_vert), intent(in) :: all_nodal_grad
    integer(kind=ENTIER), intent(in) :: id_elem, method
    real(kind=DOUBLE), dimension(3, 5), intent(inout) :: grad

    real(kind=DOUBLE), parameter :: eps=1e-3_DOUBLE

    integer(kind=ENTIER) :: j, id_vert, var, pw
    real(kind=DOUBLE), dimension(5) :: weight_sum, w, scale
    real(kind=DOUBLE), dimension(3, 5) :: central_grad
    real(kind=DOUBLE) :: wt, vol_sum

    pw = merge(1, 2, method == 7)
    w = conserv_to_primit(sol(:, id_elem))
    scale(1) = w(1)
    scale(2:4) = sqrt(sum(w(2:4)**2) + gamma*w(5)/w(1))
    scale(5) = w(5)

    grad(:, :) = 0.0_DOUBLE
    weight_sum(:) = 0.0_DOUBLE
    central_grad(:, :) = 0.0_DOUBLE
    vol_sum = 0.0_DOUBLE
    do j=1, mesh%elem(id_elem)%n_vert
      id_vert = mesh%elem(id_elem)%vert(j)
      do var=1, 5
        wt = mesh%vert(id_vert)%volume/(eps+cell_oi(all_nodal_grad(:, var, id_vert), scale(var)))**pw
        grad(:, var) = grad(:, var) + wt*all_nodal_grad(:, var, id_vert)
        weight_sum(var) = weight_sum(var) + wt
      end do
      central_grad(:, :) = central_grad(:, :) + mesh%vert(id_vert)%volume*all_nodal_grad(:, :, id_vert)
      vol_sum = vol_sum + mesh%vert(id_vert)%volume
    end do

    if (method == 9) then
      central_grad = central_grad/vol_sum
      do var=1, 5
        wt = vol_sum/(eps+cell_oi(central_grad(:, var), scale(var)))**pw
        grad(:, var) = grad(:, var) + wt*central_grad(:, var)
        weight_sum(var) = weight_sum(var) + wt
      end do
    end if

    do var=1, 5
      grad(:, var) = grad(:, var)/weight_sum(var)
    end do
  contains
    pure function cell_oi(g, sc)
      real(kind=DOUBLE), dimension(3), intent(in) :: g
      real(kind=DOUBLE), intent(in) :: sc
      real(kind=DOUBLE) :: cell_oi
      integer(kind=ENTIER) :: k
      cell_oi = 0.0_DOUBLE
      do k=1, mesh%elem(id_elem)%n_vert
        cell_oi = max(cell_oi, abs(dot_product(g, &
          mesh%vert(mesh%elem(id_elem)%vert(k))%coord - mesh%elem(id_elem)%coord)))
      end do
      cell_oi = cell_oi/sc
    end function cell_oi
  end subroutine compute_cell_grad_normalized_oi

  pure function OI(grad)
    implicit none

    real(kind=DOUBLE), dimension(3), intent(in) :: grad
    real(kind=DOUBLE) :: OI

    OI = norm2(grad(:))
  end function OI

  subroutine compute_right_state(mesh, id_sub_face, re, sol_l, sol_r)
    use ns_global_data_module, only: bc_val, t, &
      bc_euler_id, BC_EULER_WALL, BC_EULER_ADHERENCE_WALL, BC_EULER_FREESTREAM, &
      BC_EULER_OUTFLOWSUPERSONIC, BC_EULER_INFLOW_POND, &
      BC_EULER_INOUT_DOUBLE_MACH, BC_EULER_DOUBLE_MACH_BOTTOM, &
      BC_EULER_POTENTIAL_FLOW_2D, BC_EULER_POTENTIAL_FLOW_3D
    use ns_euler_exact_sol_module, only: sol_potential_flow_2d, sol_potential_flow_3d
    implicit none

    type(mesh_type), intent(in) :: mesh
    integer(kind=ENTIER), intent(in) :: id_sub_face, re
    real(kind=DOUBLE), dimension(5), intent(in) :: sol_l
    real(kind=DOUBLE), dimension(5), intent(inout) :: sol_r

    integer(kind=ENTIER) :: id_face
    real(kind=DOUBLE), dimension(3) :: face_coord
    real(kind=DOUBLE), dimension(5) :: w_pf

    if (re > 0) then
      print*, "re > 0, bad use of compute right sate !"
      error stop
    else if (re == 0) then !Default option wall
      sol_r(:) = sol_l
      sol_r(2:4) = sol_r(2:4) &
        - 2.0_DOUBLE*dot_product(sol_r(2:4), mesh%sub_face(id_sub_face)%norm)*mesh%sub_face(id_sub_face)%norm
    else !!Boundary
      select case (bc_euler_id(-re))
      case (BC_EULER_OUTFLOWSUPERSONIC)
        sol_r = sol_l
      case (BC_EULER_FREESTREAM)
        sol_r = primit_to_conserv(bc_val(:, -re))
      case (BC_EULER_INFLOW_POND)
        sol_r = primit_to_conserv(bc_val(:, -re))
        if (dot_product(sol_r(2:4), mesh%sub_face(id_sub_face)%norm) > 0.0_DOUBLE) then
          sol_r = sol_l
        end if
      case (BC_EULER_WALL)
        sol_r(:) = sol_l
        sol_r(2:4) = sol_r(2:4) &
          - 2.0_DOUBLE*dot_product(sol_r(2:4), mesh%sub_face(id_sub_face)%norm)*mesh%sub_face(id_sub_face)%norm
      case (BC_EULER_ADHERENCE_WALL)
        sol_r(:) = sol_l
        sol_r(2:4) = 2.0_DOUBLE*sol_l(1)*bc_val(2:4, -re) - sol_l(2:4)
        sol_r(5) = sol_l(5) - 0.5_DOUBLE*sol_l(1)*norm2(sol_l(2:4)/sol_l(1))**2 &
          + 0.5_DOUBLE*sol_l(1)*norm2(sol_r(2:4)/sol_r(1))**2
      case (BC_EULER_INOUT_DOUBLE_MACH)
        id_face = mesh%sub_face(id_sub_face)%mesh_face
        face_coord = mesh%face(id_face)%coord
        if (face_coord(2) > 1.732_DOUBLE*(face_coord(1) - 0.1667_DOUBLE - 10.0_DOUBLE*t)) then
          sol_r = primit_to_conserv((/8.0_DOUBLE, 7.145_DOUBLE, -4.125_DOUBLE, 0.0_DOUBLE, 116.5_DOUBLE/))
        else
          sol_r = primit_to_conserv((/1.4_DOUBLE, 0.0_DOUBLE, 0.0_DOUBLE, 0.0_DOUBLE, 1.0_DOUBLE/))
        end if
      case (BC_EULER_DOUBLE_MACH_BOTTOM)
        id_face = mesh%sub_face(id_sub_face)%mesh_face
        face_coord = mesh%face(id_face)%coord
        if (face_coord(1) < 0.1667_DOUBLE) then
          sol_r = primit_to_conserv((/8.0_DOUBLE, 7.145_DOUBLE, -4.125_DOUBLE, 0.0_DOUBLE, 116.5_DOUBLE/))
        else
          sol_r(:) = sol_l
          sol_r(2:4) = sol_r(2:4) &
            - 2.0_DOUBLE*dot_product(sol_r(2:4), mesh%sub_face(id_sub_face)%norm)*mesh%sub_face(id_sub_face)%norm
        end if
      case (BC_EULER_POTENTIAL_FLOW_2D)
        id_face = mesh%sub_face(id_sub_face)%mesh_face
        face_coord = mesh%face(id_face)%coord
        call sol_potential_flow_2d(face_coord, w_pf)
        sol_r = primit_to_conserv(w_pf)
      case (BC_EULER_POTENTIAL_FLOW_3D)
        id_face = mesh%sub_face(id_sub_face)%mesh_face
        face_coord = mesh%face(id_face)%coord
        call sol_potential_flow_3d(face_coord, w_pf)
        sol_r = primit_to_conserv(w_pf)
      case default
        print *, "BC TYPE NOT RECOGNIZED !"
        error stop
      end select
    end if
  end subroutine compute_right_state

  pure function is_wall(re)
    use ns_global_data_module, only: bc_euler_id, BC_EULER_WALL
    implicit none

    integer(kind=ENTIER), intent(in) :: re
    logical :: is_wall

    if (re > 0) then
      is_wall = .FALSE.
    else if (re == 0) then
      is_wall = .TRUE.
    else
      is_wall = bc_euler_id(-re) == BC_EULER_WALL
    end if
  end function is_wall

  subroutine reconstruct_lr_w(mesh, sol, grad, id_vert, id_sub_face, le, re, &
      second_order, sol_w_l, sol_w_r)
    implicit none

    type(mesh_type), intent(in) :: mesh
    real(kind=DOUBLE), dimension(5, mesh%n_elems), intent(in) :: sol
    real(kind=DOUBLE), dimension(:, :, :), intent(in) :: grad
    integer(kind=ENTIER), intent(in) :: id_vert, id_sub_face, le, re
    logical, intent(in) :: second_order
    real(kind=DOUBLE), dimension(5), intent(out) :: sol_w_l, sol_w_r

    real(kind=DOUBLE), dimension(5) :: sol_ghost

    sol_w_l = conserv_to_primit(sol(:, le))
    if (second_order) sol_w_l = sol_w_l + &
      matmul(transpose(grad(:, :, le)), mesh%vert(id_vert)%coord - mesh%elem(le)%coord)
    if (re > 0) then
      sol_w_r = conserv_to_primit(sol(:, re))
      if (second_order) sol_w_r = sol_w_r + &
        matmul(transpose(grad(:, :, re)), mesh%vert(id_vert)%coord - mesh%elem(re)%coord)
    else
      call compute_right_state(mesh, id_sub_face, re, primit_to_conserv(sol_w_l), sol_ghost)
      sol_w_r = conserv_to_primit(sol_ghost)
    end if
  end subroutine reconstruct_lr_w

  subroutine compute_nodal_grad(mesh, id_vert, sol, nodal_grad)
    use linear_solver_module, only: tensor_product, &
      pseudo_inverse_inplace_lapack, print_mat
    implicit none

    type(mesh_type), intent(in) :: mesh
    integer(kind=ENTIER), intent(in) :: id_vert
    real(kind=DOUBLE), dimension(5, mesh%n_elems), intent(in) :: sol
    real(kind=DOUBLE), dimension(3, 5), intent(inout) :: nodal_grad

    integer(kind=ENTIER) :: i, id_sub_face, id_face, le, re
    real(kind=DOUBLE), dimension(5) :: sol_w_l, sol_w_r
    real(kind=DOUBLE), dimension(3, 3) :: mat

    nodal_grad = 0.0_DOUBLE
    mat = 0.0_DOUBLE
    do i=1, mesh%vert(id_vert)%n_sub_faces_neigh
      id_sub_face = mesh%vert(id_vert)%sub_face_neigh(i)
      id_face = mesh%sub_face(id_sub_face)%mesh_face
      le = mesh%face(id_face)%left_neigh
      re = mesh%face(id_face)%right_neigh
      if( re > 0 ) then
        sol_w_l = conserv_to_primit(sol(:, le))
        sol_w_r = conserv_to_primit(sol(:, re))
        nodal_grad = nodal_grad &
          + mesh%sub_face(id_sub_face)%area&
          * tensor_product(mesh%sub_face(id_sub_face)%norm, &
          sol_w_r - sol_w_l)
        mat = mat &
          + mesh%sub_face(id_sub_face)%area&
          * tensor_product(mesh%sub_face(id_sub_face)%norm, &
          mesh%elem(re)%coord - mesh%elem(le)%coord)
      end if
    end do
    call pseudo_inverse_inplace_lapack(3, mat)
    nodal_grad = matmul(mat, nodal_grad)
    if( mesh%vert(id_vert)%is_bound ) nodal_grad = 0.0_DOUBLE
  end subroutine compute_nodal_grad

  subroutine compute_vert_div_rot(mesh, id_vert, sol, div, rot)
    use linear_solver_module, only: cross_product
    implicit none

    type(mesh_type), intent(in) :: mesh
    integer(kind=ENTIER), intent(in) :: id_vert
    real(kind=DOUBLE), dimension(5, mesh%n_elems), intent(in) :: sol
    real(kind=DOUBLE), dimension(3), intent(inout) :: rot
    real(kind=DOUBLE), intent(inout) :: div

    integer(kind=ENTIER) :: i, id_sub_face, id_face, le, re
    real(kind=DOUBLE), dimension(5) :: sol_w_l, sol_w_r

    div = 0.0_DOUBLE
    rot = 0.0_DOUBLE
    do i=1, mesh%vert(id_vert)%n_sub_faces_neigh
      id_sub_face = mesh%vert(id_vert)%sub_face_neigh(i)
      id_face = mesh%sub_face(id_sub_face)%mesh_face
      le = mesh%face(id_face)%left_neigh
      re = mesh%face(id_face)%right_neigh
      if( re > 0 ) then
        sol_w_l = conserv_to_primit(sol(:, le))
        sol_w_r = conserv_to_primit(sol(:, re))
        div = div &
          + mesh%sub_face(id_sub_face)%area&
          * dot_product(mesh%sub_face(id_sub_face)%norm, &
          sol_w_r(2:4) - sol_w_l(2:4))
        rot = rot &
          + mesh%sub_face(id_sub_face)%area&
          * cross_product(mesh%sub_face(id_sub_face)%norm, &
          sol_w_r(2:4) - sol_w_l(2:4))
      end if
    end do

    div = div / mesh%vert(id_vert)%volume
    rot = rot / mesh%vert(id_vert)%volume

    if( mesh%vert(id_vert)%is_bound ) then
      div = 0.0_DOUBLE
      rot = 0.0_DOUBLE
    end if
  end subroutine compute_vert_div_rot

  function omega_ducros(mesh, sol, id_elem) result(omega)
    implicit none

    type(mesh_type), intent(in) :: mesh
    integer(kind=ENTIER), intent(in) :: id_elem
    real(kind=DOUBLE), dimension(5, mesh%n_elems), intent(in) :: sol
    real(kind=DOUBLE) :: omega

    integer(kind=ENTIER) :: j, id_sub_elem, id_vert
    real(kind=DOUBLE) :: div, a, b
    real(kind=DOUBLE), dimension(3) :: rot

    a = 0.0_DOUBLE
    b = 0.0_DOUBLE
    do j=1, mesh%elem(id_elem)%n_sub_elems
      id_sub_elem = mesh%elem(id_elem)%sub_elem(j)
      id_vert = mesh%sub_elem(id_sub_elem)%mesh_vert
      call compute_vert_div_rot(mesh, id_vert, sol, div, rot)
      a = a + mesh%sub_elem(id_sub_elem)%volume * abs(div)**2
      b = b + mesh%sub_elem(id_sub_elem)%volume &
        * (abs(div)**2 + 5*norm2(rot)**2)
    end do
    omega = a/(b+1e-4_DOUBLE)
  end function omega_ducros

  subroutine flux_limiting(mesh, sol, rhs, rhs_o2, sum_lambda, cfl)
    use mpi
    implicit none

    type(mesh_type), intent(in) :: mesh
    real(kind=DOUBLE), dimension(5, mesh%n_elems), intent(in) :: sol
    real(kind=DOUBLE), dimension(5, mesh%n_elems), intent(inout) :: rhs
    real(kind=DOUBLE), dimension(5, mesh%n_elems), intent(in) :: rhs_o2
    real(kind=DOUBLE), dimension(mesh%n_elems), intent(in) :: sum_lambda
    real(kind=DOUBLE), intent(in) :: cfl

    integer(kind=ENTIER) :: i
    integer :: mpi_ierr
    real(kind=DOUBLE) :: omega, dt

    if (cfl > 1e4_DOUBLE) then  ! pas quasi infini : volume/dt negligeable, reduction globale evitee
      dt = 1e30_DOUBLE
    else
      dt = 1e10
      do i = 1, mesh%n_elems
        if( .not. mesh%elem(i)%is_ghost ) then
          dt = min(dt, mesh%elem(i)%volume/sum_lambda(i))
        end if
      end do
      dt = cfl * dt
      call MPI_ALLREDUCE(MPI_IN_PLACE, dt, 1, MPI_DOUBLE, &
        MPI_MIN, MPI_COMM_WORLD, mpi_ierr)
    end if

    do i=1, mesh%n_elems
      if( .not. mesh%elem(i)%is_ghost ) then
        omega = max_omega_for_positivity(sol(:, i) &
          + rhs(:, i)/(mesh%elem(i)%volume/dt + sum_lambda(i)), &
          (rhs_o2(:, i) - rhs(:, i))/(mesh%elem(i)%volume/dt + sum_lambda(i)))
        rhs(:, i) = rhs(:, i) + min(1.0_DOUBLE, omega) * (rhs_o2(:, i) - rhs(:, i))
      end if
    end do

    !do i=1, mesh%n_elems
    !  if( .not. mesh%elem(i)%is_ghost ) then
    !    rhs(:, i) = rhs(:, i) &
    !      + (1.0_DOUBLE - omega_ducros(mesh, sol, i)) * (rhs_o2(:, i) - rhs(:, i))
    !  end if
    !end do
  end subroutine flux_limiting
end module ns_euler_recon_module
