! subfvnssilvia: Navier-Stokes with the Euler part of subfvsilvia (compute_rhs of silvia_base_module) and the viscous,
! heat conduction and point implicit parts of subfvns (src/ns), in pseudo-time to the steady state.
program silvia_ns_main
  use mpi
  use precision_module
  use mpi_module
  use mesh_module
  use mesh_reading_module
  use mesh_geometry_module
  use mesh_connectivity_module
  use silvia_base_module
  use ns_euler_module, only: add_timedisc_and_solve
  use ns_io_module, only: write_sol, init_residual_file, write_iter_info, restart_from_vtu_file
  use ns_anderson_module, only: anderson_update
  use ns_global_data_module, only: ns_t => t
  use ns_vectorial_diffusion_module, only: compute_mu, build_momentum_diff_mat_into_global_mat_diag
  use ns_diffusion_module, only: build_diff_mat_into_global_mat_diag

  implicit none

  integer :: mpi_ierr
  integer(kind=ENTIER) :: me, num_procs, fn_residual, iter, i, count_rate, count_max, start_count, aa_used
  logical :: aa_restarted
  type(mesh_type) :: mesh
  type(mpi_send_recv_type) :: mpi_send_recv
  real(kind=DOUBLE), allocatable :: sol(:, :), sol_w(:, :), soln(:, :), sol_prev(:, :), rhs(:, :), delta_sol(:, :)
  real(kind=DOUBLE), allocatable :: sum_lambda(:)
  real(kind=DOUBLE), allocatable :: mat_diag(:, :, :), grad(:, :, :), hess(:, :, :, :), grad_p(:, :, :), hess_p(:, :, :, :)
  real(kind=DOUBLE), allocatable :: qpw(:, :, :), qpw_face(:, :, :), qpw_vol(:, :, :)
  real(kind=DOUBLE), allocatable :: cell_grad(:, :, :), nodal_grad(:, :, :), vp(:, :), h_p(:), mat_h_p(:, :, :)
  real(kind=DOUBLE) :: res, res_vect(5), time, dt_pseudo

  call MPI_INIT(mpi_ierr)
  call MPI_COMM_SIZE(MPI_COMM_WORLD, num_procs, mpi_ierr)
  call MPI_COMM_RANK(MPI_COMM_WORLD, me, mpi_ierr)

  call read_input_parameters('input_data.f')
  call init_flags()
  call set_ns_parameters()
  if (me == 0) print *, "SUBFVNSSILVIA order ", order, " scheme ", scheme_id, " derivatives ", trim(deriv_method), &
    " diffusion ", activate_diffusion

  call read_mesh_msh(mesh, meshfile_path, meshfile, n_bc, bc_name, me, num_procs, mpi_send_recv)
  if (use_cylinder_map) call map_cylinder(mesh, dim_cylinder_map)
  call build_mesh(mesh, num_procs, mpi_send_recv, .true., boundary_2d)
  call compute_geometry_mesh(mesh, .true., boundary_2d, me, num_procs, .false.)
  if (order >= 3) call compute_cell_moments(mesh)
  aho_gg_boundary_ls = gg_boundary_ls
  aho_eps_weight_h = aho_eps_h
  aho_hess_oi_from_grad = hess_oi_grad

  allocate(sol(5, mesh%n_elems), sol_w(5, mesh%n_elems), soln(5, mesh%n_elems), sol_prev(5, mesh%n_elems))
  allocate(rhs(5, mesh%n_elems))
  allocate(delta_sol(5, mesh%n_elems), sum_lambda(mesh%n_elems), mat_diag(5, 5, mesh%n_elems))
  allocate(grad(5, 3, mesh%n_elems), hess(5, 3, 3, mesh%n_elems), grad_p(5, 3, mesh%n_vert), hess_p(5, 3, 3, mesh%n_vert))
  allocate(cell_grad(3, 5, mesh%n_elems), nodal_grad(3, 5, mesh%n_vert), vp(3, mesh%n_vert), h_p(mesh%n_vert))
  allocate(mat_h_p(3, 3, mesh%n_vert), qpw_face(4, 9, mesh%n_faces), qpw_vol(4, 8, mesh%n_elems))
  delta_sol = 0.0_DOUBLE; cell_grad = 0.0_DOUBLE; nodal_grad = 0.0_DOUBLE; vp = 0.0_DOUBLE; h_p = 0.0_DOUBLE
  mat_h_p = 0.0_DOUBLE
  call compute_sub_face_qpw(mesh, qpw)
  if (.not. subface_quad) call compute_face_qpw(mesh, qpw_face)
  call compute_vol_qpw(mesh, qpw_vol)

  call init_sol(mesh, qpw_vol, sol, int(num_procs))
  if (init_restart) call restart_from_vtu_file(mesh, sol, restart_file, me, num_procs)
  if (num_procs > 1) call mpi_memory_exchange(mpi_send_recv, mesh%n_elems, 5, sol)

  call init_residual_file(me, fn_residual, mesh)
  time = 0.0_DOUBLE; iter = 0; res = final_res + 1.0_DOUBLE
  call system_clock(count_rate=count_rate, count_max=count_max)
  call system_clock(start_count)
  ! pseudo-time loop of subfvns: midpoint at order >= 2, ghost exchange overlapped by the update at order 1
  do while (res > final_res .and. iter <= n_max_iter)
    if (use_anderson .and. aa_depth > 0) sol_prev = sol
    call compute_residual(sol)
    if (order >= 2) then
      soln = sol
      call add_timedisc_and_solve(mesh, sol, rhs, mat_diag, sum_lambda, &
        delta_sol, res, res_vect, num_procs, me, 2.0_DOUBLE, 1.0_DOUBLE, cfl, time, dt_pseudo)
      if (num_procs > 1) call mpi_memory_exchange(mpi_send_recv, mesh%n_elems, 5, sol)
      call compute_residual(sol)
      call add_timedisc_and_solve(mesh, soln, rhs, mat_diag, sum_lambda, &
        delta_sol, res, res_vect, num_procs, me, 1.0_DOUBLE, 1.0_DOUBLE, cfl, time, dt_pseudo)
      sol = soln
    else
      call add_timedisc_and_solve(mesh, sol, rhs, mat_diag, sum_lambda, &
        delta_sol, res, res_vect, num_procs, me, 1.0_DOUBLE, 1.0_DOUBLE, cfl, time, dt_pseudo, mpi_send_recv)
    end if
    if (use_anderson .and. aa_depth > 0 .and. iter >= aa_start) &
      call anderson_update(mesh, int(aa_depth, ENTIER), sol_prev, sol, num_procs, aa_used, aa_restarted)
    if (num_procs > 1 .and. (order >= 2 .or. (use_anderson .and. aa_depth > 0 .and. iter >= aa_start))) &
      call mpi_memory_exchange(mpi_send_recv, mesh%n_elems, 5, sol)
    ns_t = time
    call write_iter_info(iter, res, res_vect, me, fn_residual, start_count, count_rate, &
      mesh, sol, delta_sol, cell_grad, nodal_grad, vp, h_p, mat_h_p)
    iter = iter + 1
    time = time + dt_pseudo
  end do

  call write_sol(mesh, sol, delta_sol, cell_grad, vp, h_p, mat_h_p, me, -1)
  call MPI_FINALIZE(mpi_ierr)

contains

  ! Residual rhs = - sum of the fluxes, diagonal blocks mat_diag and sum_lambda for the point implicit step:
  ! Euler part of silvia (per unit volume, hence * volume), viscous and heat conduction parts of subfvns
  subroutine compute_residual(u)
    implicit none

    real(kind=DOUBLE), intent(in) :: u(:, :)
    real(kind=DOUBLE), allocatable :: mu_arr(:)
    real(kind=DOUBLE) :: mu0corr

    do i = 1, mesh%n_elems
      sol_w(:, i) = conserv_to_primit(u(:, i))
    end do
    if (subface_quad) then
      call compute_rhs(mesh, qpw, u, sol_w, grad, hess, grad_p, hess_p, rhs, sum_lambda, time, &
        int(num_procs), mpi_send_recv)
    else
      call compute_rhs(mesh, qpw_face, u, sol_w, grad, hess, grad_p, hess_p, rhs, sum_lambda, time, &
        int(num_procs), mpi_send_recv)
    end if
    do i = 1, mesh%n_elems
      rhs(:, i) = rhs(:, i)*mesh%elem(i)%volume
    end do
    mat_diag = 0.0_DOUBLE
    if (activate_diffusion) then
      allocate(mu_arr(mesh%n_elems))
      call compute_mu(mesh, u, num_procs, mu_arr, mu0corr)
      call build_momentum_diff_mat_into_global_mat_diag(mesh, mat_diag, rhs, u, mu_arr, mu0corr)
      call build_diff_mat_into_global_mat_diag(mesh, mat_diag, rhs, u, mu_arr)
    end if
  end subroutine compute_residual

  ! The subfvns routines read their parameters from ns_global_data_module: copy those of the silvia input, then the
  ! boundary and scheme ids of subfvns from them
  subroutine set_ns_parameters()
    use ns_global_data_module, only: ns_n_bc => n_bc, ns_bc_name => bc_name, ns_bc_type => bc_type, &
      ns_bc_val => bc_val, ns_bc_type_V => bc_type_V, ns_bc_val_V => bc_val_V, ns_bc_type_T => bc_type_T, &
      ns_bc_val_T => bc_val_T, ns_scheme => scheme, ns_method => method, ns_init_flags => init_flags, &
      ns_Cv_p => Cv_p, ns_mu_p => mu_p, ns_use_sutherland => use_sutherland, ns_mu0 => mu0, ns_T0 => T0, &
      ns_cfl => cfl, ns_tmax => tmax, ns_bc_style => bc_style, ns_boundary_2d => boundary_2d, &
      ns_activate_diffusion => activate_diffusion, ns_local_time_step => local_time_step, &
      ns_second_order => second_order, ns_compute_coeffs => compute_coeffs, ns_coeffs_surf => coeffs_surf, &
      ns_pinf => pinf, ns_rhoinf => rhoinf, ns_vinf => vinf, ns_init_restart => init_restart, &
      ns_restart_file => restart_file, ns_write_residual => write_residual, ns_n_iter_residual => n_iter_residual, &
      ns_n_iter_print => n_iter_print, ns_n_iter_write_sol => n_iter_write_sol
    implicit none

    ns_n_bc = n_bc; ns_bc_name = bc_name; ns_bc_type = bc_type; ns_bc_val = bc_val
    ns_bc_type_V = bc_type_V; ns_bc_val_V = bc_val_V; ns_bc_type_T = bc_type_T; ns_bc_val_T = bc_val_T
    ns_scheme = scheme; ns_method = method
    ns_Cv_p = Cv_p; ns_mu_p = mu_p; ns_use_sutherland = use_sutherland; ns_mu0 = mu0; ns_T0 = T0
    ns_cfl = cfl; ns_tmax = tmax; ns_bc_style = bc_style; ns_boundary_2d = boundary_2d
    ns_activate_diffusion = activate_diffusion; ns_local_time_step = local_time_step; ns_second_order = order >= 2
    ns_compute_coeffs = compute_coeffs; ns_coeffs_surf = coeffs_surf; ns_pinf = pinf; ns_rhoinf = rhoinf; ns_vinf = vinf
    ns_init_restart = init_restart; ns_restart_file = restart_file
    ns_write_residual = write_residual; ns_n_iter_residual = n_iter_residual
    ns_n_iter_print = n_iter_print; ns_n_iter_write_sol = n_iter_write_sol
    call ns_init_flags()
  end subroutine set_ns_parameters
end program silvia_ns_main
