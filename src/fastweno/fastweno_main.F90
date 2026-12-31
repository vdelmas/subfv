! subfvfastweno : face-based finite volumes, Euler, first order or degree 1 to 6 (CWENOZ, WENO, shared-stencil WENO)
program main
  use mpi
  use precision_module
  use mpi_module
  use mesh_module
  use mesh_geometry_module
  use mesh_reading_module
  use mesh_connectivity_module
  use mesh2d_geometry_module, only: mesh_is_2d
  use io_module
  use fastweno_data_module
  use fastweno_recon_module
  use fastweno_euler_module
  implicit none

  integer(kind=ENTIER) :: me, num_procs, mpi_ierr, iter, i
  integer(kind=8) :: counts(3)
  type(mesh_type) :: mesh
  type(mpi_send_recv_type) :: mpi_send_recv
  real(kind=DOUBLE), dimension(:, :), allocatable :: sol, u1, u2, u3
  real(kind=DOUBLE), dimension(:, :, :), allocatable :: poly
  real(kind=DOUBLE), dimension(:), allocatable :: sum_lambda
  real(kind=DOUBLE) :: t, dt, t0, times(3), tot0(5), tot1(5)
  character(len=255) :: input_file

  call MPI_INIT(mpi_ierr)
  call MPI_COMM_SIZE(MPI_COMM_WORLD, num_procs, mpi_ierr)
  call MPI_COMM_RANK(MPI_COMM_WORLD, me, mpi_ierr)

  input_file = "input_data.f"
  if (command_argument_count() >= 1) call get_command_argument(1, input_file)
  call read_input_parameters(input_file)

  call read_mesh_msh(mesh, meshfile_path, meshfile, n_bc, bc_name, me, num_procs, mpi_send_recv)
  call build_mesh(mesh, num_procs, mpi_send_recv, .TRUE., boundary_2d)
  call compute_geometry_mesh(mesh, .TRUE., boundary_2d, me, num_procs)
  if (mesh_is_2d(mesh)) ndim = 2
  call set_defaults()
  call init_faces(mesh)
  if (recon_id /= RECON_O1) call init_reconstruction(mesh, me, num_procs, mpi_send_recv)

  allocate(sol(5, mesh%n_elems), u1(5, mesh%n_elems), u2(5, mesh%n_elems), u3(5, mesh%n_elems), sum_lambda(mesh%n_elems))
  allocate(poly(nk, 5, merge(0, mesh%n_elems, recon_id == RECON_O1)))
  call init_sol(mesh, sol, mpi_send_recv, num_procs)
  if (write_vtu) call write_sol(0)
  tot0 = totals()

  t = 0.0_DOUBLE; iter = 0
  t0 = MPI_WTIME()
  do while (t < tmax .and. iter < n_max_iter)
    if (recon_id == RECON_O1) then
      call euler_step(mesh, sol, poly, u1, sum_lambda, t, dt, .true., mpi_send_recv, num_procs)
      sol = u1
    else if (nrk == 10) then   ! SSPRK(10,4), Ketcheson 2008, in ten Euler steps of dt/6
      u1 = sol
      do i = 1, 10
        call euler_step(mesh, u1, poly, u3, sum_lambda, t + dt*merge(i - 1, i - 4, i <= 5)/6.0_DOUBLE, dt, &
          i == 1, mpi_send_recv, num_procs)
        if (i == 5) then
          u2 = (sol + 9.0_DOUBLE*u3)/25.0_DOUBLE
          u1 = 0.6_DOUBLE*sol + 0.4_DOUBLE*u3
        else if (i == 10) then
          sol = u2 + 0.6_DOUBLE*u3
        else
          u1 = u3
        end if
      end do
    else   ! SSPRK(3,3)
      call euler_step(mesh, sol, poly, u1, sum_lambda, t, dt, .true., mpi_send_recv, num_procs)
      call euler_step(mesh, u1, poly, u2, sum_lambda, t + dt, dt, .false., mpi_send_recv, num_procs)
      u1 = 0.75_DOUBLE*sol + 0.25_DOUBLE*u2
      call euler_step(mesh, u1, poly, u2, sum_lambda, t + 0.5_DOUBLE*dt, dt, .false., mpi_send_recv, num_procs)
      sol = (sol + 2.0_DOUBLE*u2)/3.0_DOUBLE
    end if
    t = t + dt; iter = iter + 1
    if (me == 0 .and. mod(iter, n_iter_print) == 0) print *, iter, t, dt
    if (write_vtu .and. n_iter_write_sol > 0) then
      if (mod(iter, n_iter_write_sol) == 0) call write_sol(iter/n_iter_write_sol)
    end if
  end do
  times = (/MPI_WTIME() - t0, time_recon, time_flux/)

  if (write_vtu) call write_sol(-1)
  tot1 = totals()
  counts = 0_8
  do i = 1, mesh%n_elems
    if (.not. mesh%elem(i)%is_ghost) counts(1) = counts(1) + 1
  end do
  counts(2) = n_scaled; counts(3) = n_limited
  call MPI_ALLREDUCE(MPI_IN_PLACE, counts, 3, MPI_INTEGER8, MPI_SUM, MPI_COMM_WORLD, mpi_ierr)
  call MPI_ALLREDUCE(MPI_IN_PLACE, times, 3, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD, mpi_ierr)
  if (me == 0) then
    print '(a,a,a,i10,a,i8,a,es14.7)', " [end] ", &
      trim(recon)//" P"//achar(48 + merge(0, degree, recon_id == RECON_O1)), "  cells", counts(1), "  iterations", iter, "  t", t
    print '(a,3f10.3,a,3f9.3)', " [time] total, reconstruction, flux (s)", times, &
      "   per cell and iteration (us)", times*num_procs*1e6_DOUBLE/(real(counts(1), DOUBLE)*iter)
    print '(a,i12,a,i12)', " [positivity] scaled cells", counts(2), "  limited faces", counts(3)
    print '(a,5es10.2)', " [conservation] change of the totals", tot1 - tot0
  end if
  if (init_isentropic_vortex .or. init_wave) call compute_error(mesh, sol, t, me)
  call MPI_FINALIZE(mpi_ierr)

contains
  function totals() result(s)
    implicit none
    real(kind=DOUBLE) :: s(5)
    integer(kind=ENTIER) :: k
    s = 0.0_DOUBLE
    do k = 1, mesh%n_elems
      if (.not. mesh%elem(k)%is_ghost) s = s + mesh%elem(k)%volume*sol(:, k)
    end do
    call MPI_ALLREDUCE(MPI_IN_PLACE, s, 5, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD, mpi_ierr)
  end function totals

  subroutine write_sol(iaff)
    implicit none
    integer(kind=ENTIER), intent(in) :: iaff
    integer(kind=ENTIER) :: k, fn_vtu, fn_pvtu
    real(kind=DOUBLE), allocatable :: w(:, :)
    character(len=255) :: fname

    allocate(w(5, mesh%n_elems))
    do k = 1, mesh%n_elems
      w(:, k) = conserv_to_primit(sol(:, k))
    end do
    write (fname, *) iaff
    fname = "output_"//trim(adjustl(fname))
    call open_file_vtu(mesh, fname, fn_vtu, fn_pvtu)
    call write_file_vtu_start_cell_data(mesh, fname, fn_vtu, fn_pvtu)
    call write_file_vtu_cell_scalar(mesh, fname, fn_vtu, fn_pvtu, w(1, :), "Density")
    call write_file_vtu_cell_scalar(mesh, fname, fn_vtu, fn_pvtu, w(5, :), "Pressure")
    call write_file_vtu_cell_vector(mesh, fname, fn_vtu, fn_pvtu, w(2:4, :), "Velocity")
    call write_file_vtu_end_cell_data(mesh, fname, fn_vtu, fn_pvtu)
    call close_file_vtu(mesh, fname, fn_vtu, fn_pvtu)
  end subroutine write_sol
end program main
