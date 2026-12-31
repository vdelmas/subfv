! Native 2D geometry filling the 3D mesh_type: faces are edges (n_vert = 2),
! face%area = length, elem%volume = area, sub_face = half edge, sub_elem = corner.
module mesh2d_geometry_module
  use mpi
  use precision_module
  use mesh_module
  implicit none

  private
  public :: mesh2d_extract_bathy, compute_geometry_mesh_2d, check_mesh_2d, mesh_is_2d

contains

  ! A 2D mesh is one whose faces are all edges.
  logical function mesh_is_2d(mesh)
    type(mesh_type), intent(in) :: mesh
    integer(kind=ENTIER) :: i
    mesh_is_2d = (mesh%n_faces > 0)
    do i = 1, mesh%n_faces
      if (mesh%face(i)%n_vert /= 2) then
        mesh_is_2d = .false.
        return
      end if
    end do
  end function mesh_is_2d

  subroutine fatal2d(msg)
    character(len=*), intent(in) :: msg
    integer :: mpi_ierr
    print *, achar(27)//"[31m[-] mesh2d: "//trim(msg)//achar(27)//"[0m"
    call MPI_ABORT(MPI_COMM_WORLD, 1, mpi_ierr)
  end subroutine fatal2d

  ! Signed shoelace area and area centroid of an element (vertex order as stored).
  pure subroutine elem_shoelace(mesh, ie, area, cent)
    type(mesh_type), intent(in) :: mesh
    integer(kind=ENTIER), intent(in) :: ie
    real(kind=DOUBLE), intent(out) :: area
    real(kind=DOUBLE), dimension(2), intent(out) :: cent

    integer(kind=ENTIER) :: j, n
    real(kind=DOUBLE), dimension(2) :: a, b, o
    real(kind=DOUBLE) :: cr

    n = mesh%elem(ie)%n_vert
    o = mesh%vert(mesh%elem(ie)%vert(1))%coord(1:2)
    area = 0.0_DOUBLE
    cent = 0.0_DOUBLE
    do j = 1, n
      a = mesh%vert(mesh%elem(ie)%vert(j))%coord(1:2) - o
      b = mesh%vert(mesh%elem(ie)%vert(1 + mod(j, n)))%coord(1:2) - o
      cr = a(1)*b(2) - a(2)*b(1)
      area = area + 0.5_DOUBLE*cr
      cent = cent + cr*(a + b)/6.0_DOUBLE
    end do
    cent = o + cent/area
  end subroutine elem_shoelace

  ! z of the vertices (bathymetry) kept aside, CuteFlow planimetric cell value
  ! (weights = distance to the vertex average), then the mesh is flattened.
  subroutine mesh2d_extract_bathy(mesh, z_vert, z_elem)
    type(mesh_type), intent(inout) :: mesh
    real(kind=DOUBLE), dimension(:), allocatable, intent(out) :: z_vert, z_elem

    integer(kind=ENTIER) :: i, j, n, iv
    real(kind=DOUBLE), dimension(2) :: xg
    real(kind=DOUBLE) :: d, sw, sz

    allocate (z_vert(mesh%n_vert), z_elem(mesh%n_elems))
    do i = 1, mesh%n_vert
      z_vert(i) = mesh%vert(i)%coord(3)
    end do
    do i = 1, mesh%n_elems
      n = mesh%elem(i)%n_vert
      xg = 0.0_DOUBLE
      do j = 1, n
        xg = xg + mesh%vert(mesh%elem(i)%vert(j))%coord(1:2)
      end do
      xg = xg/real(n, DOUBLE)
      sw = 0.0_DOUBLE
      sz = 0.0_DOUBLE
      do j = 1, n
        iv = mesh%elem(i)%vert(j)
        d = norm2(mesh%vert(iv)%coord(1:2) - xg)
        sw = sw + d
        sz = sz + d*z_vert(iv)
      end do
      z_elem(i) = sz/sw
    end do
    do i = 1, mesh%n_vert
      mesh%vert(i)%coord(3) = 0.0_DOUBLE
    end do
  end subroutine mesh2d_extract_bathy

  ! Same outputs as compute_geometry_mesh, from 2D (planimetric) formulas: coord(3) is ignored.
  subroutine compute_geometry_mesh_2d(mesh, use_sub_entities)
    type(mesh_type), intent(inout) :: mesh
    logical, intent(in) :: use_sub_entities

    integer(kind=ENTIER) :: i, j, n, p, ie, iv, iv1, iv2, ia, ib, isf, iface, nbad
    real(kind=DOUBLE), dimension(:), allocatable :: sgn
    real(kind=DOUBLE), dimension(2) :: cent, d, nrm
    real(kind=DOUBLE) :: area, len, s

    do i = 1, mesh%n_faces
      if (mesh%face(i)%n_vert /= 2) call fatal2d("a face is not an edge: not a 2D mesh")
    end do

    ! cells: area, centroid, orientation of the stored vertex loop
    allocate (sgn(mesh%n_elems))
    nbad = 0
    do i = 1, mesh%n_elems
      call elem_shoelace(mesh, i, area, cent)
      if (abs(area) <= 0.0_DOUBLE) nbad = nbad + 1
      sgn(i) = sign(1.0_DOUBLE, area)
      mesh%elem(i)%volume = abs(area)
      mesh%elem(i)%coord = [cent(1), cent(2), 0.0_DOUBLE]
    end do
    if (nbad > 0) call fatal2d("zero-area cell(s)")

    ! edges: unit normal outward of the left cell, from its own loop orientation
    do i = 1, mesh%n_faces
      iv1 = mesh%face(i)%vert(1)
      iv2 = mesh%face(i)%vert(2)
      ie = mesh%face(i)%left_neigh
      n = mesh%elem(ie)%n_vert
      p = 0
      do j = 1, n
        if (mesh%elem(ie)%vert(j) == iv1) p = j
      end do
      if (p == 0) call fatal2d("face vertex not in its left cell")
      if (mesh%elem(ie)%vert(1 + mod(p, n)) == iv2) then
        ia = iv1; ib = iv2
      else
        ia = iv2; ib = iv1
      end if
      d = mesh%vert(ib)%coord(1:2) - mesh%vert(ia)%coord(1:2)
      len = norm2(d)
      nrm = sgn(ie)*[d(2), -d(1)]/len
      mesh%face(i)%area = len
      mesh%face(i)%norm = [nrm(1), nrm(2), 0.0_DOUBLE]
      mesh%face(i)%coord = [0.5_DOUBLE*(mesh%vert(iv1)%coord(1:2) + mesh%vert(iv2)%coord(1:2)), 0.0_DOUBLE]
    end do

    if (use_sub_entities) then
      ! half edges
      do i = 1, mesh%n_sub_faces
        iface = mesh%sub_face(i)%mesh_face
        mesh%sub_face(i)%norm = mesh%face(iface)%norm
        mesh%sub_face(i)%area = 0.5_DOUBLE*mesh%face(iface)%area
      end do
      ! corners (v, mid edge, centroid, mid edge): 1/2 sum over the two half edges of (x_v - c).n_out l
      do i = 1, mesh%n_sub_elems
        ie = mesh%sub_elem(i)%mesh_elem
        iv = mesh%sub_elem(i)%mesh_vert
        area = 0.0_DOUBLE
        do j = 1, mesh%sub_elem(i)%n_sub_faces
          isf = mesh%sub_elem(i)%sub_face(j)
          iface = mesh%sub_face(isf)%mesh_face
          s = merge(1.0_DOUBLE, -1.0_DOUBLE, mesh%face(iface)%left_neigh == ie)
          area = area + 0.5_DOUBLE*s*mesh%sub_face(isf)%area* &
            dot_product(mesh%vert(iv)%coord(1:2) - mesh%elem(ie)%coord(1:2), mesh%sub_face(isf)%norm(1:2))
        end do
        mesh%sub_elem(i)%volume = area
      end do
      ! dual cell areas
      do i = 1, mesh%n_vert
        mesh%vert(i)%volume = 0.0_DOUBLE
        do j = 1, mesh%vert(i)%n_sub_elems_neigh
          mesh%vert(i)%volume = mesh%vert(i)%volume + mesh%sub_elem(mesh%vert(i)%sub_elem_neigh(j))%volume
        end do
      end do
    end if

    ! boundary vertices: on an edge with a single cell (no b2d z-face exclusion needed)
    do i = 1, mesh%n_vert
      mesh%vert(i)%is_bound = .false.
      do j = 1, mesh%vert(i)%n_faces_neigh
        if (mesh%face(mesh%vert(i)%face_neigh(j))%right_neigh <= 0) mesh%vert(i)%is_bound = .true.
      end do
    end do
  end subroutine compute_geometry_mesh_2d

  ! Closure, orientation and corner-sum checks on owned cells; returns the global
  ! number of failures (worst errors printed by rank 0 if verbose). MPI only if num_procs > 1.
  integer(kind=ENTIER) function check_mesh_2d(mesh, use_sub_entities, me, num_procs, verbose) result(nfail)
    type(mesh_type), intent(in) :: mesh
    logical, intent(in) :: use_sub_entities
    integer(kind=ENTIER), intent(in) :: me, num_procs
    logical, intent(in) :: verbose

    integer(kind=ENTIER) :: i, j, iface, nloc(3), nglob(3), mpi_ierr
    real(kind=DOUBLE), dimension(2) :: clos
    real(kind=DOUBLE) :: s, per, csum, emax(4), gmax(4)
    real(kind=DOUBLE), parameter :: tol = 1e-12_DOUBLE

    nloc = 0
    emax = 0.0_DOUBLE
    do i = 1, mesh%n_elems
      if (mesh%elem(i)%is_ghost) cycle
      clos = 0.0_DOUBLE
      per = 0.0_DOUBLE
      do j = 1, mesh%elem(i)%n_faces
        iface = mesh%elem(i)%face(j)
        s = merge(1.0_DOUBLE, -1.0_DOUBLE, mesh%face(iface)%left_neigh == i)
        clos = clos + s*mesh%face(iface)%area*mesh%face(iface)%norm(1:2)
        per = per + mesh%face(iface)%area
        ! outward normal must point from the centroid to the edge
        if (s*dot_product(mesh%face(iface)%norm(1:2), &
          mesh%face(iface)%coord(1:2) - mesh%elem(i)%coord(1:2)) <= 0.0_DOUBLE) nloc(2) = nloc(2) + 1
      end do
      emax(1) = max(emax(1), norm2(clos)/per)
      if (norm2(clos)/per > tol) nloc(1) = nloc(1) + 1
      if (use_sub_entities) then
        csum = 0.0_DOUBLE
        do j = 1, mesh%elem(i)%n_sub_elems
          csum = csum + mesh%sub_elem(mesh%elem(i)%sub_elem(j))%volume
          if (mesh%sub_elem(mesh%elem(i)%sub_elem(j))%volume <= 0.0_DOUBLE) nloc(3) = nloc(3) + 1
        end do
        ! roundoff scales with perimeter^2, not with the area (slivers)
        emax(3) = max(emax(3), abs(csum - mesh%elem(i)%volume)/per**2)
        emax(4) = max(emax(4), abs(csum - mesh%elem(i)%volume)/mesh%elem(i)%volume)
        if (abs(csum - mesh%elem(i)%volume) > tol*per**2) nloc(3) = nloc(3) + 1
      end if
      do j = 1, mesh%elem(i)%n_faces
        if (abs(mesh%face(mesh%elem(i)%face(j))%norm(3)) > 0.0_DOUBLE) nloc(2) = nloc(2) + 1
      end do
    end do
    nglob = nloc
    gmax = emax
    if (num_procs > 1) then
      call MPI_ALLREDUCE(nloc, nglob, 3, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, mpi_ierr)
      call MPI_REDUCE(emax, gmax, 4, MPI_DOUBLE_PRECISION, MPI_MAX, 0, MPI_COMM_WORLD, mpi_ierr)
    end if
    if (me == 0 .and. verbose) then
      print '(a,i0,a,es9.2)', " [mesh2d] closure sum(l n_out)/perimeter > 1e-12: ", nglob(1), &
        " cells, max ", gmax(1)
      print '(a,i0)', " [mesh2d] inward or non-planar normals: ", nglob(2)
      if (use_sub_entities) print '(a,i0,a,es9.2,a,es9.2)', &
        " [mesh2d] corner areas (|sum - area| > 1e-12 perimeter^2 or <= 0): ", nglob(3), &
        " failures, max /perimeter^2 ", gmax(3), ", max /area ", gmax(4)
    end if
    nfail = sum(nglob)
  end function check_mesh_2d
end module mesh2d_geometry_module
