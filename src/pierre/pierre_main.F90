! Minimal test program: reads and builds a mesh, then prints its size.
program main
  use mpi
  use precision_module
  use mpi_module
  use mesh_module
  use mesh_reading_module
  use mesh_connectivity_module
  use mesh_geometry_module
  implicit none

  integer, parameter :: mnbc = 10
  character(len=255) :: meshfile_path = '', meshfile = ''
  integer(kind=ENTIER) :: n_bc = 0
  character(len=255), dimension(mnbc) :: bc_name = ''
  logical :: boundary_2d = .false.
  namelist /INPUT_PARAM/ meshfile_path, meshfile, n_bc, bc_name, boundary_2d

  type(mesh_type) :: mesh
  type(mpi_send_recv_type) :: mpi_send_recv
  integer :: mpi_ierr, me, num_procs, funit
  integer(kind=ENTIER) :: i, n_loc
  real(kind=DOUBLE) :: volume

  call MPI_INIT(mpi_ierr)
  call MPI_COMM_SIZE(MPI_COMM_WORLD, num_procs, mpi_ierr)
  call MPI_COMM_RANK(MPI_COMM_WORLD, me, mpi_ierr)

  open(newunit=funit, file='input_data.f')
  read(nml=INPUT_PARAM, unit=funit)
  close(funit)

  call read_mesh_msh(mesh, meshfile_path, meshfile, n_bc, bc_name, me, num_procs, mpi_send_recv)
  call build_mesh(mesh, num_procs, mpi_send_recv, .true., boundary_2d)
  call compute_geometry_mesh(mesh, .true., boundary_2d, me, num_procs)

  ! Count only the cells owned by this rank (ghosts excluded)
  n_loc = 0
  volume = 0.0_DOUBLE
  do i = 1, mesh%n_elems
    if (mesh%elem(i)%is_ghost) cycle
    n_loc = n_loc + 1
    volume = volume + mesh%elem(i)%volume
    
  end do
  print '(a,i5,a,i10,a,i10,a,i10)', 'rank ', me, '  vertices ', mesh%n_vert, &
    '  faces ', mesh%n_faces, '  owned cells ', n_loc

  call MPI_ALLREDUCE(MPI_IN_PLACE, n_loc, 1, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, mpi_ierr)
  call MPI_ALLREDUCE(MPI_IN_PLACE, volume, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD, mpi_ierr)
  if (me == 0) print '(a,i10,a,es16.8)', 'total cells ', n_loc, '  total volume ', volume

  call MPI_FINALIZE(mpi_ierr)
end program main
