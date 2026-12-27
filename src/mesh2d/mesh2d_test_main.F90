! Standalone check of the native 2D path: parallel CGNS read (ParMETIS, ghosts),
! build_mesh, bathymetry extraction, 2D geometry, ghost exchange, 2D VTU output.
! usage: mpirun -n N subfvmesh2dtest mesh.cgns out_prefix [bc_name ...]
program mesh2d_test
  use mpi
  use precision_module
  use mpi_module
  use mesh_module
  use mesh_connectivity_module
  use dist_mesh_module
  use mesh2d_geometry_module
  implicit none

  type(mesh_type) :: mesh
  type(mpi_send_recv_type) :: mpi_send_recv
  integer(kind=ENTIER) :: me, num_procs, mpi_ierr, n_bc, i, j, k, iface, nfail, tag
  character(len=255) :: meshfile, prefix, empty
  character(len=255), dimension(:), allocatable :: bc_name
  real(kind=DOUBLE), dimension(:), allocatable :: z_vert, z_elem, blen, gblen
  real(kind=DOUBLE), dimension(:, :), allocatable :: sol
  real(kind=DOUBLE), dimension(4) :: loc_s, glob_s
  real(kind=DOUBLE), dimension(2) :: gerr, lerr
  integer(kind=ENTIER), dimension(:), allocatable :: nbf, gnbf
  integer(kind=ENTIER), dimension(2) :: lcount, gcount

  call MPI_INIT(mpi_ierr)
  call MPI_COMM_RANK(MPI_COMM_WORLD, me, mpi_ierr)
  call MPI_COMM_SIZE(MPI_COMM_WORLD, num_procs, mpi_ierr)

  if (command_argument_count() < 2) then
    if (me == 0) print *, "usage: subfvmesh2dtest mesh.cgns out_prefix [bc_name ...]"
    call MPI_ABORT(MPI_COMM_WORLD, 1, mpi_ierr)
  end if
  call get_command_argument(1, meshfile)
  call get_command_argument(2, prefix)
  n_bc = command_argument_count() - 2
  allocate (bc_name(max(n_bc, 1)))
  do i = 1, n_bc
    call get_command_argument(2 + i, bc_name(i))
  end do
  empty = ""

  ! same sequence as a solver main, with the 2D geometry in place of compute_geometry_mesh
  call read_mesh_cgns_dist(mesh, empty, meshfile, n_bc, bc_name, me, num_procs, mpi_send_recv, 1)
  call build_mesh(mesh, num_procs, mpi_send_recv, .true., .false.)
  call mesh2d_extract_bathy(mesh, z_vert, z_elem)
  call compute_geometry_mesh_2d(mesh, .true.)
  nfail = check_mesh_2d(mesh, .true., me, num_procs, .true.)

  ! global sums on owned cells: count, area, bathymetry volume, dual areas of owned-cell corners
  loc_s = 0.0_DOUBLE
  allocate (blen(0:n_bc), gblen(0:n_bc), nbf(0:n_bc), gnbf(0:n_bc))
  blen = 0.0_DOUBLE
  nbf = 0
  do i = 1, mesh%n_elems
    if (mesh%elem(i)%is_ghost) cycle
    loc_s(1) = loc_s(1) + 1.0_DOUBLE
    loc_s(2) = loc_s(2) + mesh%elem(i)%volume
    loc_s(3) = loc_s(3) + mesh%elem(i)%volume*z_elem(i)
    do j = 1, mesh%elem(i)%n_sub_elems
      loc_s(4) = loc_s(4) + mesh%sub_elem(mesh%elem(i)%sub_elem(j))%volume
    end do
    ! exterior edges of an owned cell are true boundaries (its neighbours are all held)
    do j = 1, mesh%elem(i)%n_faces
      iface = mesh%elem(i)%face(j)
      if (mesh%face(iface)%right_neigh <= 0) then
        tag = -mesh%face(iface)%right_neigh
        blen(tag) = blen(tag) + mesh%face(iface)%area
        nbf(tag) = nbf(tag) + 1
      end if
    end do
  end do
  call MPI_REDUCE(loc_s, glob_s, 4, MPI_DOUBLE_PRECISION, MPI_SUM, 0, MPI_COMM_WORLD, mpi_ierr)
  call MPI_REDUCE(blen, gblen, n_bc + 1, MPI_DOUBLE_PRECISION, MPI_SUM, 0, MPI_COMM_WORLD, mpi_ierr)
  call MPI_REDUCE(nbf, gnbf, n_bc + 1, MPI_INTEGER, MPI_SUM, 0, MPI_COMM_WORLD, mpi_ierr)

  ! ghost exchange: owned cells send f(centroid) and z_elem, ghosts compare with their own values
  allocate (sol(2, mesh%n_elems))
  do i = 1, mesh%n_elems
    if (mesh%elem(i)%is_ghost) then
      sol(:, i) = -1.0e30_DOUBLE
    else
      sol(1, i) = test_f(mesh%elem(i)%coord)
      sol(2, i) = z_elem(i)
    end if
  end do
  call mpi_memory_exchange(mpi_send_recv, mesh%n_elems, 2_ENTIER, sol)
  lerr = 0.0_DOUBLE
  lcount = 0
  do i = 1, mesh%n_elems
    if (.not. mesh%elem(i)%is_ghost) cycle
    lcount(1) = lcount(1) + 1
    lerr(1) = max(lerr(1), abs(sol(1, i) - test_f(mesh%elem(i)%coord)))
    lerr(2) = max(lerr(2), abs(sol(2, i) - z_elem(i)))
  end do
  do i = 1, mesh%n_vert
    if (mesh%vert(i)%is_bound) lcount(2) = lcount(2) + 1
  end do
  call MPI_REDUCE(lerr, gerr, 2, MPI_DOUBLE_PRECISION, MPI_MAX, 0, MPI_COMM_WORLD, mpi_ierr)
  call MPI_REDUCE(lcount, gcount, 2, MPI_INTEGER, MPI_SUM, 0, MPI_COMM_WORLD, mpi_ierr)

  if (me == 0) then
    print '(a,i0,a)', " [mesh2d] ranks ", num_procs, ":"
    print '(a,i0)', "   owned cells          ", nint(glob_s(1))
    print '(a,es23.15)', "   total area           ", glob_s(2)
    print '(a,es23.15)', "   sum of corner areas  ", glob_s(4)
    print '(a,es23.15)', "   int z_b dA (cells)   ", glob_s(3)
    do k = 0, n_bc
      if (k == 0) then
        print '(a,i8,a,es23.15)', "   boundary tag 0 (none)  edges ", gnbf(k), "  length ", gblen(k)
      else
        print '(a,i2,a,a12,a,i8,a,es23.15)', "   boundary tag ", k, " ", trim(bc_name(k)), &
          " edges ", gnbf(k), "  length ", gblen(k)
      end if
    end do
    print '(a,i0,a,2es10.2)', "   ghost cells ", gcount(1), ", max |ghost - local| (f, z_b): ", gerr
    if (nfail == 0 .and. maxval(gerr) == 0.0_DOUBLE) then
      print '(a)', " [mesh2d] OK"
    else
      print '(a)', achar(27)//"[31m [mesh2d] FAILED"//achar(27)//"[0m"
    end if
  end if

  call write_vtu_2d()
  call MPI_FINALIZE(mpi_ierr)

contains

  pure real(kind=DOUBLE) function test_f(x)
    real(kind=DOUBLE), dimension(3), intent(in) :: x
    test_f = sin(3.0_DOUBLE*x(1)) + cos(5.0_DOUBLE*x(2)) + x(1)*x(2)
  end function test_f

  ! Owned cells as VTK polygons, points lifted to z = bathymetry; one piece per rank.
  subroutine write_vtu_2d()
    integer :: fu, q, off
    character(len=300) :: fname
    integer(kind=ENTIER) :: nown

    nown = count(.not. mesh%elem(1:mesh%n_elems)%is_ghost)
    write (fname, '(a,a,i4.4,a)') trim(prefix), "_", me, ".vtu"
    open (newunit=fu, file=trim(fname), status="replace")
    write (fu, '(a)') "<?xml version='1.0'?>"
    write (fu, '(a)') "<VTKFile type='UnstructuredGrid' version='0.1' byte_order='LittleEndian'>"
    write (fu, '(a)') "<UnstructuredGrid>"
    write (fu, '(a,i0,a,i0,a)') "<Piece NumberOfPoints='", mesh%n_vert, "' NumberOfCells='", nown, "'>"
    write (fu, '(a)') "<Points><DataArray type='Float64' NumberOfComponents='3' format='ascii'>"
    do q = 1, mesh%n_vert
      write (fu, '(3es24.15)') mesh%vert(q)%coord(1:2), z_vert(q)
    end do
    write (fu, '(a)') "</DataArray></Points>"
    write (fu, '(a)') "<Cells><DataArray type='Int64' Name='connectivity' format='ascii'>"
    do q = 1, mesh%n_elems
      if (mesh%elem(q)%is_ghost) cycle
      write (fu, '(8i12)') mesh%elem(q)%vert(:) - 1
    end do
    write (fu, '(a)') "</DataArray><DataArray type='Int64' Name='offsets' format='ascii'>"
    off = 0
    do q = 1, mesh%n_elems
      if (mesh%elem(q)%is_ghost) cycle
      off = off + mesh%elem(q)%n_vert
      write (fu, '(i12)') off
    end do
    write (fu, '(a)') "</DataArray><DataArray type='UInt8' Name='types' format='ascii'>"
    do q = 1, mesh%n_elems
      if (mesh%elem(q)%is_ghost) cycle
      write (fu, '(i3)') 7
    end do
    write (fu, '(a)') "</DataArray></Cells>"
    write (fu, '(a)') "<CellData Scalars='z_b'>"
    call cell_field(fu, "z_b", 1)
    call cell_field(fu, "area", 2)
    call cell_field(fu, "rank", 3)
    write (fu, '(a)') "</CellData>"
    write (fu, '(a)') "<PointData Scalars='dual_area'>"
    write (fu, '(a)') "<DataArray type='Float64' Name='dual_area' format='ascii'>"
    do q = 1, mesh%n_vert
      write (fu, '(es24.15)') mesh%vert(q)%volume
    end do
    write (fu, '(a)') "</DataArray></PointData>"
    write (fu, '(a)') "</Piece></UnstructuredGrid></VTKFile>"
    close (fu)

    if (me == 0) then
      write (fname, '(a,a)') trim(prefix), ".pvtu"
      open (newunit=fu, file=trim(fname), status="replace")
      write (fu, '(a)') "<?xml version='1.0'?>"
      write (fu, '(a)') "<VTKFile type='PUnstructuredGrid' version='0.1' byte_order='LittleEndian'>"
      write (fu, '(a)') "<PUnstructuredGrid GhostLevel='0'>"
      write (fu, '(a)') "<PPoints><PDataArray type='Float64' NumberOfComponents='3'/></PPoints>"
      write (fu, '(a)') "<PCellData Scalars='z_b'><PDataArray type='Float64' Name='z_b'/>"// &
        "<PDataArray type='Float64' Name='area'/><PDataArray type='Float64' Name='rank'/></PCellData>"
      write (fu, '(a)') "<PPointData Scalars='dual_area'><PDataArray type='Float64' Name='dual_area'/></PPointData>"
      do q = 0, num_procs - 1
        write (fu, '(a,a,a,i4.4,a)') "<Piece Source='", trim(basename(prefix)), "_", q, ".vtu'/>"
      end do
      write (fu, '(a)') "</PUnstructuredGrid></VTKFile>"
      close (fu)
    end if
  end subroutine write_vtu_2d

  subroutine cell_field(fu, name, what)
    integer, intent(in) :: fu, what
    character(len=*), intent(in) :: name
    integer :: q
    write (fu, '(a,a,a)') "<DataArray type='Float64' Name='", name, "' format='ascii'>"
    do q = 1, mesh%n_elems
      if (mesh%elem(q)%is_ghost) cycle
      select case (what)
      case (1)
        write (fu, '(es24.15)') z_elem(q)
      case (2)
        write (fu, '(es24.15)') mesh%elem(q)%volume
      case default
        write (fu, '(es24.15)') real(me, DOUBLE)
      end select
    end do
    write (fu, '(a)') "</DataArray>"
  end subroutine cell_field

  pure function basename(path) result(b)
    character(len=*), intent(in) :: path
    character(len=len(path)) :: b
    integer :: q
    q = index(path, "/", back=.true.)
    b = path(q + 1:)
  end function basename
end program mesh2d_test
