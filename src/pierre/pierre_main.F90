! GCL test on the unit cube made of a single hexahedron (see gcl_test_cube):
! reads and builds the mesh, runs the test once with n_steps time steps,
! prints the error norms and writes the per-step errors to
! output_gcl_step_errors.dat (and VTU/PVTU files every n_write steps).
program main
  use mpi
  use precision_module
  use mpi_module
  use mesh_module
  use mesh_reading_module
  use mesh_connectivity_module
  use mesh_geometry_module
  use gcl_test_cube
  implicit none

  integer, parameter :: mnbc = 10
  character(len=255) :: meshfile_path = '', meshfile = ''
  integer(kind=ENTIER) :: n_bc = 0
  character(len=255), dimension(mnbc) :: bc_name = ''
  logical :: boundary_2d = .false.
  ! n_steps: number of time steps over [0, t_final]
  ! n_write: write a VTU/PVTU file every n_write steps (0: none)
  integer(kind=ENTIER) :: n_steps = 20, n_write = 0
  namelist /INPUT_PARAM/ meshfile_path, meshfile, n_bc, bc_name, boundary_2d, &
    n_steps, n_write

  type(mesh_type) :: mesh
  type(mpi_send_recv_type) :: mpi_send_recv
  integer :: mpi_ierr, me, num_procs, funit
  integer(kind=ENTIER) :: i
  real(kind=DOUBLE), dimension(:, :), allocatable :: err_step
  real(kind=DOUBLE), dimension(n_methods) :: err_total, err_l1, err_l2, err_linf

  call MPI_INIT(mpi_ierr)
  call MPI_COMM_SIZE(MPI_COMM_WORLD, num_procs, mpi_ierr)
  call MPI_COMM_RANK(MPI_COMM_WORLD, me, mpi_ierr)

  open(newunit=funit, file='input_data.f')
  read(nml=INPUT_PARAM, unit=funit)
  close(funit)

  call read_mesh_msh(mesh, meshfile_path, meshfile, n_bc, bc_name, me, num_procs, mpi_send_recv)
  call build_mesh(mesh, num_procs, mpi_send_recv, .true., boundary_2d)
  call compute_geometry_mesh(mesh, .true., boundary_2d, me, num_procs)

  allocate(err_step(n_methods, n_steps))
  call gcl_error_test_cube(mesh, n_steps, err_step, err_total, err_l1, err_l2, err_linf, &
    n_write=n_write)

  print '(a8,2x,a11,4a14)', 'N', 'method', 'Linf', 'L1', 'L2', '|total|'
  call print_gcl_error_summary(n_steps, err_total, err_l1, err_l2, err_linf)

  ! Per-step errors: step index, t^{n+1}, then one column per method
  open(newunit=funit, file='output_gcl_step_errors.dat')
  write(funit, '(a,*(2x,a))') '# step  t', (trim(method_name(i)), i = 1, n_methods)
  do i = 1, n_steps
    write(funit, '(i8,*(es24.15))') i, real(i, DOUBLE)*t_final/real(n_steps, DOUBLE), &
      err_step(:, i)
  end do
  close(funit)

  call MPI_FINALIZE(mpi_ierr)
end program main
