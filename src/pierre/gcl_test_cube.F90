! GCL test on a single hexahedron: the unit cube [0,1]^3 whose four bottom
! vertices are fixed and whose four top vertices each travel once around a
! different circle (different plane, different radius) during [0, T], so
! that the mesh is the unit cube again at t = T.
!
! Each time step x^n -> x^{n+1} is a straight-line motion at the chord
! velocity w^n = (x^{n+1} - x^n)/dt, with x^{n+1} the exact position on the
! circles at t^{n+1}. The GCL error of the step is
!   e^n = (V^{n+1} - V^n) - dt * sum_{f of c} sum_{p of f} w_p^n . G_pcf
! where V is elem%volume_gcl (the fan volume whose gradient is C_pcf) and
! G_pcf is one of three corner vectors (index "method"):
!   1  An           classic sub-face vectors A_pcf n_pcf at t^n
!   2  GCL_n        GCL corner vectors C_pcf at t^n
!   3  GCL_Simpson  Simpson average over the step,
!                   (C(x^n) + 4 C(x^{n+1/2}) + C(x^{n+1}))/6, x^{n+1/2} being
!                   the midpoint of the chord (not the point on the circle)
! Expected behaviour when dt is halved:
!   method   per step (Linf)   cumulated (L1, total)
!   1        O(dt)             O(1)
!   2        O(dt^2)           O(dt)
!   3        round-off         round-off
! Since V^N = V^0, the total error (V^N - V^0) - dt sum_n sum_p w.G equals
! the signed sum of the e^n; Linf and L1 tell whether steps compensate.
module gcl_test_cube
  use mpi
  use precision_module
  use mesh_module
  use mesh_geometry_module
  use io_module
  implicit none

  private

  public :: gcl_error_test_cube
  public :: write_gcl_cube_vtu
  public :: write_gcl_cube_subfaces_vtu
  public :: print_gcl_error_summary
  public :: n_methods, method_name, t_final

  integer(kind=ENTIER), parameter :: n_methods = 3
  character(len=11), dimension(n_methods), parameter :: method_name = &
    [character(len=11) :: 'An', 'GCL_n', 'GCL_Simpson']

  ! Duration of the test = period of every circular motion
  real(kind=DOUBLE), parameter :: t_final = 1.0_DOUBLE
  real(kind=DOUBLE), parameter :: pi = acos(-1.0_DOUBLE)

  ! Motion of the four top vertices, indexed by corner k:
  !   k = 1 (0,0,1), 2 (1,0,1), 3 (1,1,1), 4 (0,1,1).
  ! Vertex k travels once around the circle of radius rot_radius(k) lying in
  ! the plane of normal rot_normal(:,k) and passing through its cube
  ! position; rot_dir(:,k) is the direction from the circle centre to that
  ! position (projected onto the plane and normalised at run time).
  real(kind=DOUBLE), dimension(3, 4), parameter :: corner_pos = reshape([ &
    0.0_DOUBLE, 0.0_DOUBLE, 1.0_DOUBLE, &
    1.0_DOUBLE, 0.0_DOUBLE, 1.0_DOUBLE, &
    1.0_DOUBLE, 1.0_DOUBLE, 1.0_DOUBLE, &
    0.0_DOUBLE, 1.0_DOUBLE, 1.0_DOUBLE], [3, 4])
  real(kind=DOUBLE), dimension(3, 4), parameter :: rot_normal = reshape([ &
    1.0_DOUBLE, 0.0_DOUBLE, 0.0_DOUBLE, &
    0.0_DOUBLE, 1.0_DOUBLE, 1.0_DOUBLE, &
    1.0_DOUBLE, 1.0_DOUBLE, 1.0_DOUBLE, &
    -1.0_DOUBLE, 0.0_DOUBLE, 2.0_DOUBLE], [3, 4])
  real(kind=DOUBLE), dimension(3, 4), parameter :: rot_dir = reshape([ &
    0.0_DOUBLE, 0.0_DOUBLE, 1.0_DOUBLE, &
    1.0_DOUBLE, 0.0_DOUBLE, 0.0_DOUBLE, &
    1.0_DOUBLE, -1.0_DOUBLE, 0.0_DOUBLE, &
    0.0_DOUBLE, 1.0_DOUBLE, 0.0_DOUBLE], [3, 4])
  real(kind=DOUBLE), dimension(4), parameter :: rot_radius = &
    [0.10_DOUBLE, 0.15_DOUBLE, 0.20_DOUBLE, 0.12_DOUBLE]

contains

  ! Runs the test with n time steps of size dt = t_final/n.
  !   err_step(m, i)  GCL error e^{i-1} of step i for method m
  !   err_total(m)    (V^N - V^0) - dt sum_n sum_p w_p.G_pcf
  !   err_l1/l2/linf  discrete norms of err_step(m, :) (see compute_error_norms)
  ! Optional: every n_write steps (and at the last step) a VTU/PVTU file
  ! <vtu_prefix>_<i> (see write_gcl_cube_vtu) and a VTU file
  ! <vtu_prefix>_subfaces_<i> (see write_gcl_cube_subfaces_vtu) are written in
  ! the current directory; n_write <= 0 (the default) writes nothing.
  ! vtu_prefix defaults to 'output', as the solvers.
  subroutine gcl_error_test_cube(mesh, n, err_step, err_total, err_l1, err_l2, err_linf, &
      n_write, vtu_prefix)
    implicit none
    type(mesh_type), intent(inout) :: mesh
    integer(kind=ENTIER), intent(in) :: n
    real(kind=DOUBLE), dimension(n_methods, n), intent(out) :: err_step
    real(kind=DOUBLE), dimension(n_methods), intent(out) :: err_total, err_l1, err_l2, err_linf
    integer(kind=ENTIER), intent(in), optional :: n_write
    character(len=*), intent(in), optional :: vtu_prefix

    integer(kind=ENTIER) :: list_mobile_nodes(4)
    integer(kind=ENTIER) :: k, m, n_write_, i_vtu
    real(kind=DOUBLE) :: dt, vol_0, vol_n
    real(kind=DOUBLE), dimension(n_methods) :: phi, sum_phi, err_last, err_cum
    real(kind=DOUBLE), dimension(:, :), allocatable :: x_n, x_np1, nodes_velocities
    real(kind=DOUBLE), dimension(:, :, :), allocatable :: corner
    character(len=255) :: prefix, fln

    n_write_ = 0
    if (present(n_write)) n_write_ = n_write
    prefix = 'output'
    if (present(vtu_prefix)) prefix = vtu_prefix

    call check_if_mesh_is_cube(mesh)
    call snap_to_unit_cube(mesh)
    call find_mobile_nodes(mesh, list_mobile_nodes)
    call compute_geometry_mesh(mesh, .true., .false., do_check=.false.)

    allocate(nodes_velocities(3, mesh%n_vert), x_np1(3, mesh%n_vert))
    allocate(corner(3, mesh%n_sub_faces, n_methods))

    dt = t_final/real(n, DOUBLE)
    vol_0 = mesh%elem(1)%volume_gcl
    sum_phi = 0.0_DOUBLE
    err_last = 0.0_DOUBLE
    err_cum = 0.0_DOUBLE
    i_vtu = 0

    ! k = n only computes the step leaving x^N (the first step of the next
    ! period) so that the last VTU frame carries velocities and corner vectors.
    do k = 0, n
      x_n = get_vert_coords(mesh)
      call compute_nodes_velocities(mesh, real(k+1, DOUBLE)*dt, dt, list_mobile_nodes, &
        nodes_velocities)
      x_np1 = x_n + dt*nodes_velocities

      call compute_corner_vectors_an(mesh, corner(:, :, 1))
      call compute_corner_vectors_gcl(mesh, x_n, corner(:, :, 2))
      call compute_corner_vectors_gcl_simpson(mesh, x_n, x_np1, corner(:, :, 3))

      if (n_write_ > 0) then
        if (mod(k, n_write_) == 0 .or. k == n) then
          write(fln, *) i_vtu
          fln = trim(prefix)//"_"//trim(adjustl(fln))
          call write_gcl_cube_vtu(mesh, trim(fln), nodes_velocities, corner, &
            mesh%elem(1)%volume_gcl - vol_0, err_last, err_cum)
          write(fln, *) i_vtu
          fln = trim(prefix)//"_subfaces_"//trim(adjustl(fln))
          call write_gcl_cube_subfaces_vtu(mesh, trim(fln))
          i_vtu = i_vtu + 1
        end if
      end if

      if (k == n) exit

      do m = 1, n_methods
        phi(m) = compute_mesh_flux(mesh, 1, nodes_velocities, corner(:, :, m))
      end do

      vol_n = mesh%elem(1)%volume_gcl
      call move_mobile_nodes(mesh, list_mobile_nodes, x_np1)
      call compute_geometry_mesh(mesh, .true., .false., do_check=.false.)

      err_last = (mesh%elem(1)%volume_gcl - vol_n) - dt*phi
      err_step(:, k+1) = err_last
      err_cum = err_cum + err_last
      sum_phi = sum_phi + phi
    end do

    err_total = (mesh%elem(1)%volume_gcl - vol_0) - dt*sum_phi
    call compute_error_norms(err_step, err_l1, err_l2, err_linf)
  end subroutine gcl_error_test_cube

  ! Stops unless the mesh is exactly one hexahedron (8 vertices, 6
  ! quadrilateral faces) whose vertices are the corners of [0,1]^3, on a
  ! single MPI rank.
  subroutine check_if_mesh_is_cube(mesh)
    implicit none
    type(mesh_type), intent(in) :: mesh

    real(kind=DOUBLE), parameter :: tol = 1.0e-10_DOUBLE
    integer :: num_procs, mpi_ierr
    integer(kind=ENTIER) :: i, code
    logical :: seen(0:7)

    call MPI_COMM_SIZE(MPI_COMM_WORLD, num_procs, mpi_ierr)
    if (num_procs /= 1) error stop "gcl_test_cube: run on a single MPI rank"

    if (mesh%n_elems /= 1 .or. mesh%n_vert /= 8 .or. mesh%n_faces /= 6) then
      print*, "gcl_test_cube: n_elems, n_vert, n_faces =", mesh%n_elems, mesh%n_vert, mesh%n_faces
      error stop "gcl_test_cube: the mesh must be a single hexahedron"
    end if
    do i = 1, mesh%n_faces
      if (mesh%face(i)%n_vert /= 4) error stop "gcl_test_cube: every face must be a quadrilateral"
    end do

    seen = .false.
    do i = 1, mesh%n_vert
      if (any(abs(mesh%vert(i)%coord - nint(mesh%vert(i)%coord)) > tol) &
        .or. any(nint(mesh%vert(i)%coord) < 0) .or. any(nint(mesh%vert(i)%coord) > 1)) then
        print*, "gcl_test_cube: vertex", i, "at", mesh%vert(i)%coord
        error stop "gcl_test_cube: the vertices must be the corners of [0,1]^3"
      end if
      code = nint(mesh%vert(i)%coord(1)) + 2*nint(mesh%vert(i)%coord(2)) &
        + 4*nint(mesh%vert(i)%coord(3))
      seen(code) = .true.
    end do
    if (.not. all(seen)) error stop "gcl_test_cube: two vertices share a corner of [0,1]^3"
  end subroutine check_if_mesh_is_cube

  ! Puts every vertex exactly on its corner (removes mesh-file round-off),
  ! so that a run always starts from, and comes back to, the exact cube.
  subroutine snap_to_unit_cube(mesh)
    implicit none
    type(mesh_type), intent(inout) :: mesh

    integer(kind=ENTIER) :: i

    do i = 1, mesh%n_vert
      mesh%vert(i)%coord = real(nint(mesh%vert(i)%coord), DOUBLE)
    end do
  end subroutine snap_to_unit_cube

  ! list_mobile_nodes(k) = mesh vertex sitting on top corner k (see
  ! corner_pos), whatever the vertex numbering of the mesh file.
  subroutine find_mobile_nodes(mesh, list_mobile_nodes)
    implicit none
    type(mesh_type), intent(in) :: mesh
    integer(kind=ENTIER), dimension(4), intent(out) :: list_mobile_nodes

    integer(kind=ENTIER) :: i, k

    list_mobile_nodes = 0
    do i = 1, mesh%n_vert
      if (nint(mesh%vert(i)%coord(3)) /= 1) cycle
      if (nint(mesh%vert(i)%coord(2)) == 0) then
        k = 1 + nint(mesh%vert(i)%coord(1))
      else
        k = 4 - nint(mesh%vert(i)%coord(1))
      end if
      list_mobile_nodes(k) = i
    end do
    if (any(list_mobile_nodes == 0)) error stop "gcl_test_cube: top vertices not found"
  end subroutine find_mobile_nodes

  ! Exact position at time t of the vertex on top corner k:
  !   x(t) = c + r (cos(omega t) u + sin(omega t) n x u),  c = x(0) - r u,
  ! omega = 2 pi / t_final, n the unit normal of the plane, u the unit
  ! direction from the centre c to x(0) (u orthogonal to n).
  pure function mobile_node_position(k, t) result(x)
    implicit none
    integer(kind=ENTIER), intent(in) :: k
    real(kind=DOUBLE), intent(in) :: t
    real(kind=DOUBLE), dimension(3) :: x

    real(kind=DOUBLE), dimension(3) :: n, u, c
    real(kind=DOUBLE) :: omega

    n = rot_normal(:, k)/norm2(rot_normal(:, k))
    u = rot_dir(:, k) - dot_product(rot_dir(:, k), n)*n
    u = u/norm2(u)
    c = corner_pos(:, k) - rot_radius(k)*u
    omega = 2.0_DOUBLE*pi/t_final
    x = c + rot_radius(k)*(cos(omega*t)*u + sin(omega*t)*cross3(n, u))
  end function mobile_node_position

  ! Chord velocity of the step ending at t_np1: w_p = (x_p(t_np1) - x_p)/dt
  ! for the mobile vertices (x_p = current position), 0 for the fixed ones.
  ! Using the current position rather than x_p(t_np1 - dt) means round-off
  ! never accumulates: x^{n+1} is the exact point on the circle.
  subroutine compute_nodes_velocities(mesh, t_np1, dt, list_mobile_nodes, nodes_velocities)
    implicit none
    type(mesh_type), intent(in) :: mesh
    real(kind=DOUBLE), intent(in) :: t_np1, dt
    integer(kind=ENTIER), dimension(4), intent(in) :: list_mobile_nodes
    real(kind=DOUBLE), dimension(3, mesh%n_vert), intent(out) :: nodes_velocities

    integer(kind=ENTIER) :: k, p

    nodes_velocities = 0.0_DOUBLE
    do k = 1, 4
      p = list_mobile_nodes(k)
      nodes_velocities(:, p) = (mobile_node_position(k, t_np1) - mesh%vert(p)%coord)/dt
    end do
  end subroutine compute_nodes_velocities

  ! Moves the mobile vertices to x_np1 (the fixed ones are not touched).
  subroutine move_mobile_nodes(mesh, list_mobile_nodes, x_np1)
    implicit none
    type(mesh_type), intent(inout) :: mesh
    integer(kind=ENTIER), dimension(4), intent(in) :: list_mobile_nodes
    real(kind=DOUBLE), dimension(3, mesh%n_vert), intent(in) :: x_np1

    integer(kind=ENTIER) :: k, p

    do k = 1, 4
      p = list_mobile_nodes(k)
      mesh%vert(p)%coord = x_np1(:, p)
    end do
  end subroutine move_mobile_nodes

  ! Classic sub-face vectors A_pcf n_pcf at the current mesh coordinates
  ! (as computed by compute_geometry_mesh, oriented like the face).
  pure subroutine compute_corner_vectors_an(mesh, c)
    implicit none
    type(mesh_type), intent(in) :: mesh
    real(kind=DOUBLE), dimension(3, mesh%n_sub_faces), intent(out) :: c

    integer(kind=ENTIER) :: i

    do i = 1, mesh%n_sub_faces
      c(:, i) = mesh%sub_face(i)%norm*mesh%sub_face(i)%area
    end do
  end subroutine compute_corner_vectors_an

  ! Simpson average of the GCL corner vectors over a straight-line step
  ! x_n -> x_np1. The volume is cubic along the segment, so
  ! dt * sum_p w_p . Cbar_pc is exactly V(x_np1) - V(x_n).
  pure subroutine compute_corner_vectors_gcl_simpson(mesh, x_n, x_np1, c)
    implicit none
    type(mesh_type), intent(in) :: mesh
    real(kind=DOUBLE), dimension(3, mesh%n_vert), intent(in) :: x_n, x_np1
    real(kind=DOUBLE), dimension(3, mesh%n_sub_faces), intent(out) :: c

    real(kind=DOUBLE), dimension(:, :), allocatable :: c_n, c_half, c_np1

    allocate(c_n(3, mesh%n_sub_faces), c_half(3, mesh%n_sub_faces), c_np1(3, mesh%n_sub_faces))
    call compute_corner_vectors_gcl(mesh, x_n, c_n)
    call compute_corner_vectors_gcl(mesh, 0.5_DOUBLE*(x_n + x_np1), c_half)
    call compute_corner_vectors_gcl(mesh, x_np1, c_np1)
    c = (c_n + 4.0_DOUBLE*c_half + c_np1)/6.0_DOUBLE
  end subroutine compute_corner_vectors_gcl_simpson

  ! Volume swept by the boundary of cell ic per unit time:
  !   sum_{f of ic} s_f sum_{p of f} w_p . c_pf,
  ! s_f = +1 if ic is the left neighbour of f (c_pf points outwards), -1 else.
  pure function compute_mesh_flux(mesh, ic, nodes_velocities, c) result(phi)
    implicit none
    type(mesh_type), intent(in) :: mesh
    integer(kind=ENTIER), intent(in) :: ic
    real(kind=DOUBLE), dimension(3, mesh%n_vert), intent(in) :: nodes_velocities
    real(kind=DOUBLE), dimension(3, mesh%n_sub_faces), intent(in) :: c
    real(kind=DOUBLE) :: phi

    integer(kind=ENTIER) :: j, k, id_face, id_sub_face
    real(kind=DOUBLE) :: s

    phi = 0.0_DOUBLE
    do j = 1, mesh%elem(ic)%n_faces
      id_face = mesh%elem(ic)%face(j)
      s = merge(1.0_DOUBLE, -1.0_DOUBLE, mesh%face(id_face)%left_neigh == ic)
      do k = 1, mesh%face(id_face)%n_sub_faces
        id_sub_face = mesh%face(id_face)%sub_face(k)
        phi = phi + s*dot_product(nodes_velocities(:, mesh%sub_face(id_sub_face)%mesh_vert), &
          c(:, id_sub_face))
      end do
    end do
  end function compute_mesh_flux

  ! Discrete norms over the time steps, for each method m:
  !   L1 = sum_n |e^n|,  L2 = sqrt(sum_n (e^n)^2),  Linf = max_n |e^n|.
  ! With e^n = O(dt^q) per step: Linf = O(dt^q), L1 = O(dt^(q-1)),
  ! L2 = O(dt^(q-1/2)).
  pure subroutine compute_error_norms(err_step, err_l1, err_l2, err_linf)
    implicit none
    real(kind=DOUBLE), dimension(:, :), intent(in) :: err_step
    real(kind=DOUBLE), dimension(size(err_step, 1)), intent(out) :: err_l1, err_l2, err_linf

    integer(kind=ENTIER) :: m

    do m = 1, size(err_step, 1)
      err_l1(m) = sum(abs(err_step(m, :)))
      err_l2(m) = sqrt(sum(err_step(m, :)**2))
      err_linf(m) = maxval(abs(err_step(m, :)))
    end do
  end subroutine compute_error_norms

  ! VTU/PVTU file in the format of the solvers (io_module), for ParaView:
  !   point data  MeshVelocity         w_p of the step leaving this state
  !               CornerVector_<m>     sum over the faces of cell 1 of
  !                                    s_f c_pf, for each method m
  !   cell data   VolumeGCL            elem%volume_gcl
  !               VolumeChange         V - V^0
  !               StepError_<m>        e of the step that led to this state
  !               CumulatedError_<m>   sum of e since t = 0
  ! The per-vertex corner vectors are those of cell 1 (single-cell test).
  subroutine write_gcl_cube_vtu(mesh, filename, nodes_velocities, corner, dvol, err_last, err_cum)
    implicit none
    type(mesh_type), intent(in) :: mesh
    character(len=*), intent(in) :: filename
    real(kind=DOUBLE), dimension(3, mesh%n_vert), intent(in) :: nodes_velocities
    real(kind=DOUBLE), dimension(3, mesh%n_sub_faces, n_methods), intent(in) :: corner
    real(kind=DOUBLE), intent(in) :: dvol
    real(kind=DOUBLE), dimension(n_methods), intent(in) :: err_last, err_cum

    integer(kind=ENTIER) :: fn_vtu, fn_pvtu
    integer(kind=ENTIER) :: j, k, m, id_face, id_sub_face, p
    real(kind=DOUBLE) :: s
    real(kind=DOUBLE), dimension(:, :, :), allocatable :: node_corner
    real(kind=DOUBLE), dimension(:), allocatable :: cell_data

    allocate(node_corner(3, mesh%n_vert, n_methods), cell_data(mesh%n_elems))
    node_corner = 0.0_DOUBLE
    do j = 1, mesh%elem(1)%n_faces
      id_face = mesh%elem(1)%face(j)
      s = merge(1.0_DOUBLE, -1.0_DOUBLE, mesh%face(id_face)%left_neigh == 1)
      do k = 1, mesh%face(id_face)%n_sub_faces
        id_sub_face = mesh%face(id_face)%sub_face(k)
        p = mesh%sub_face(id_sub_face)%mesh_vert
        node_corner(:, p, :) = node_corner(:, p, :) + s*corner(:, id_sub_face, :)
      end do
    end do

    call open_file_vtu(mesh, filename, fn_vtu, fn_pvtu)

    call write_file_vtu_start_vert_data(mesh, filename, fn_vtu, fn_pvtu)
    call write_file_vtu_vert_vector(mesh, filename, fn_vtu, fn_pvtu, nodes_velocities, "MeshVelocity")
    do m = 1, n_methods
      call write_file_vtu_vert_vector(mesh, filename, fn_vtu, fn_pvtu, node_corner(:, :, m), &
        "CornerVector_"//trim(method_name(m)))
    end do
    call write_file_vtu_end_vert_data(mesh, filename, fn_vtu, fn_pvtu)

    call write_file_vtu_start_cell_data(mesh, filename, fn_vtu, fn_pvtu)
    cell_data = mesh%elem(:)%volume_gcl
    call write_file_vtu_cell_scalar(mesh, filename, fn_vtu, fn_pvtu, cell_data, "VolumeGCL")
    cell_data = dvol
    call write_file_vtu_cell_scalar(mesh, filename, fn_vtu, fn_pvtu, cell_data, "VolumeChange")
    do m = 1, n_methods
      cell_data = err_last(m)
      call write_file_vtu_cell_scalar(mesh, filename, fn_vtu, fn_pvtu, cell_data, &
        "StepError_"//trim(method_name(m)))
      cell_data = err_cum(m)
      call write_file_vtu_cell_scalar(mesh, filename, fn_vtu, fn_pvtu, cell_data, &
        "CumulatedError_"//trim(method_name(m)))
    end do
    call write_file_vtu_end_cell_data(mesh, filename, fn_vtu, fn_pvtu)

    call close_file_vtu(mesh, filename, fn_vtu, fn_pvtu)
  end subroutine write_gcl_cube_vtu

  ! Sub-faces of the mesh, for visualisation only, in a serial VTU file
  ! <filename>.vtu (single-rank test). Sub-face (p, f) is the quadrilateral
  !   (x_p, m_{p,p+1}, g_f, m_{p-1,p}),
  ! g_f the vertex average of face f (cgeom), m the edge midpoints. It is not
  ! planar in general: it is made of the two triangles (m_{p-1,p}, x_p, g_f)
  ! and (x_p, m_{p,p+1}, g_f) sharing the diagonal x_p - g_f, as in
  ! compute_subface_norm. Each sub-face has its own 4 points (local order
  ! x_p, m_{p,p+1}, g_f, m_{p-1,p}), so that it can be coloured on its own.
  ! Cells, told apart by the cell data Kind:
  !   Kind = 0  the 2 triangles (VTK_TRIANGLE)
  !   Kind = 1  the 4 sides of the quadrilateral (VTK_LINE)
  !   Kind = 2  the diagonal x_p - g_f (VTK_LINE)
  ! Other cell data: SubFaceId, FaceId, NodeId (mesh numbering).
  subroutine write_gcl_cube_subfaces_vtu(mesh, filename)
    implicit none
    type(mesh_type), intent(in) :: mesh
    character(len=*), intent(in) :: filename

    integer(kind=ENTIER), parameter :: n_cells_per_sub_face = 7
    integer(kind=ENTIER), dimension(n_cells_per_sub_face), parameter :: &
      cell_kind = [0, 0, 1, 1, 1, 1, 2], &
      cell_type = [5, 5, 3, 3, 3, 3, 3], &
      cell_n_pts = [3, 3, 2, 2, 2, 2, 2]
    ! Local point indices (0..3) of each cell, padded with -1
    integer(kind=ENTIER), dimension(3, n_cells_per_sub_face), parameter :: cell_pts = &
      reshape([3, 0, 2,  0, 1, 2,  0, 1, -1,  1, 2, -1,  2, 3, -1,  3, 0, -1,  0, 2, -1], &
      [3, n_cells_per_sub_face])

    integer(kind=ENTIER) :: fn, i, j, k, nv, id_face, id_vert, offset
    real(kind=DOUBLE), dimension(3) :: cp, cpp, cpm

    open(newunit=fn, file=trim(adjustl(filename))//".vtu")
    write(fn, '(a)') "<VTKFile type='UnstructuredGrid' version='1.0' byte_order='LittleEndian' &
      &header_type='UInt64'>"
    write(fn, '(a)') "<UnstructuredGrid>"
    write(fn, '(a,i0,a,i0,a)') "<Piece NumberOfPoints='", 4*mesh%n_sub_faces, &
      "' NumberOfCells='", n_cells_per_sub_face*mesh%n_sub_faces, "'>"

    write(fn, '(a)') "<Points>"
    write(fn, '(a)') "<DataArray type='Float64' Name='Points' NumberOfComponents='3' format='ascii'>"
    do i = 1, mesh%n_sub_faces
      id_vert = mesh%sub_face(i)%mesh_vert
      id_face = mesh%sub_face(i)%mesh_face
      nv = mesh%face(id_face)%n_vert
      do j = 1, nv
        if (mesh%face(id_face)%vert(j) == id_vert) k = j
      end do
      cp = mesh%vert(id_vert)%coord
      cpp = 0.5_DOUBLE*(cp + mesh%vert(mesh%face(id_face)%vert(1 + mod(k, nv)))%coord)
      cpm = 0.5_DOUBLE*(cp + mesh%vert(mesh%face(id_face)%vert(1 + mod(k - 2 + nv, nv)))%coord)
      write(fn, '(3es24.15)') cp
      write(fn, '(3es24.15)') cpp
      write(fn, '(3es24.15)') mesh%face(id_face)%cgeom
      write(fn, '(3es24.15)') cpm
    end do
    write(fn, '(a)') "</DataArray>"
    write(fn, '(a)') "</Points>"

    write(fn, '(a)') "<Cells>"
    write(fn, '(a)') "<DataArray type='Int64' Name='connectivity' format='ascii'>"
    do i = 1, mesh%n_sub_faces
      do j = 1, n_cells_per_sub_face
        write(fn, '(*(i0,1x))') 4*(i - 1) + cell_pts(1:cell_n_pts(j), j)
      end do
    end do
    write(fn, '(a)') "</DataArray>"
    write(fn, '(a)') "<DataArray type='Int64' Name='offsets' format='ascii'>"
    offset = 0
    do i = 1, mesh%n_sub_faces
      do j = 1, n_cells_per_sub_face
        offset = offset + cell_n_pts(j)
        write(fn, '(i0)') offset
      end do
    end do
    write(fn, '(a)') "</DataArray>"
    write(fn, '(a)') "<DataArray type='UInt8' Name='types' format='ascii'>"
    write(fn, '(*(i0,1x))') (cell_type, i = 1, mesh%n_sub_faces)
    write(fn, '(a)') "</DataArray>"
    write(fn, '(a)') "</Cells>"

    write(fn, '(a)') "<CellData>"
    write(fn, '(a)') "<DataArray type='Int32' Name='Kind' format='ascii'>"
    write(fn, '(*(i0,1x))') (cell_kind, i = 1, mesh%n_sub_faces)
    write(fn, '(a)') "</DataArray>"
    write(fn, '(a)') "<DataArray type='Int32' Name='SubFaceId' format='ascii'>"
    write(fn, '(*(i0,1x))') ((i, j = 1, n_cells_per_sub_face), i = 1, mesh%n_sub_faces)
    write(fn, '(a)') "</DataArray>"
    write(fn, '(a)') "<DataArray type='Int32' Name='FaceId' format='ascii'>"
    write(fn, '(*(i0,1x))') ((mesh%sub_face(i)%mesh_face, j = 1, n_cells_per_sub_face), &
      i = 1, mesh%n_sub_faces)
    write(fn, '(a)') "</DataArray>"
    write(fn, '(a)') "<DataArray type='Int32' Name='NodeId' format='ascii'>"
    write(fn, '(*(i0,1x))') ((mesh%sub_face(i)%mesh_vert, j = 1, n_cells_per_sub_face), &
      i = 1, mesh%n_sub_faces)
    write(fn, '(a)') "</DataArray>"
    write(fn, '(a)') "</CellData>"

    write(fn, '(a)') "</Piece>"
    write(fn, '(a)') "</UnstructuredGrid>"
    write(fn, '(a)') "</VTKFile>"
    close(fn)
  end subroutine write_gcl_cube_subfaces_vtu

  ! One line per method: n, Linf, L1, L2 of the step errors and total error.
  subroutine print_gcl_error_summary(n, err_total, err_l1, err_l2, err_linf)
    implicit none
    integer(kind=ENTIER), intent(in) :: n
    real(kind=DOUBLE), dimension(n_methods), intent(in) :: err_total, err_l1, err_l2, err_linf

    integer(kind=ENTIER) :: m

    do m = 1, n_methods
      print '(i8,2x,a11,4es14.4)', n, method_name(m), err_linf(m), err_l1(m), err_l2(m), &
        abs(err_total(m))
    end do
  end subroutine print_gcl_error_summary

  pure function cross3(a, b) result(c)
    implicit none
    real(kind=DOUBLE), dimension(3), intent(in) :: a, b
    real(kind=DOUBLE), dimension(3) :: c

    c(1) = a(2)*b(3) - a(3)*b(2)
    c(2) = a(3)*b(1) - a(1)*b(3)
    c(3) = a(1)*b(2) - a(2)*b(1)
  end function cross3

end module gcl_test_cube
