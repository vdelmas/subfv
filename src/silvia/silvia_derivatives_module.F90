! Cell gradients and Hessians: linear Green-Gauss operators at the vertices (quadratic-exact,
! geometric weights computed once), nonlinear blend on the cells
module silvia_derivatives_module
  use precision_module
  use mesh_module
  use mpi_module
  use mpi
  implicit none
  private
  public :: setup_derivatives, compute_derivatives

  ! blend weight of a vertex: sub-cell volume / (der_eps + beta)**der_power, beta dimensionless
  real(kind=DOUBLE), public :: der_eps = 1.0e-3_DOUBLE
  integer(kind=ENTIER), public :: der_power = 2
  ! beta: 'grad' sum (g_v.d)^2, 'hess' sum (g_v.d)^2 + (d.H_v.d/2)^2 (Jiang-Shu), d to the neighbour centroids
  character(len=8), public :: der_beta = 'grad'
  ! central candidate: volume average of the vertex candidates, weighted by its own beta (cell vertices)
  logical, public :: der_central = .false.
  ! one weight per candidate for all variables, from the density indicator (variable 1)
  logical, public :: der_common = .false.
  ! weights of subfvns method 6 (dual volume/(1e-3 + |g_v|)^2 per variable, central candidate weighted by |g_rho|)
  logical, public :: der_m6 = .false.
  ! zero vertex gradients on the boundary, as compute_nodal_grad of subfvns
  logical, public :: der_bound0 = .false.
  integer(kind=ENTIER), public :: n_cells_no_vertex = 0, n_vert_r_singular = 0

  ! symmetric 3x3 <-> 6 components (11, 22, 33, 12, 13, 23)
  integer(kind=ENTIER), parameter :: ia(6) = (/1, 2, 3, 1, 1, 2/), ib(6) = (/1, 2, 3, 2, 3, 3/)

  logical :: b2d
  logical, allocatable :: ok(:), okh(:)                   ! okh: ok and regular Hessian correction (cell blend)
  real(kind=DOUBLE), allocatable :: wg(:, :)               ! per sub-cell se: g_v = sum_se wg(:, se) u(cell of se)
  real(kind=DOUBLE), allocatable :: ev(:, :, :)            ! (3, 6, n_vert): g_v error = ev h for a quadratic
  real(kind=DOUBLE), allocatable :: rinv(:, :, :)          ! (6, 6, n_vert): Hessian chain correction
  ! boundary sub-faces closing the contour of their vertex with the boundary state (not the walls)
  logical, allocatable :: cl(:)
  real(kind=DOUBLE), allocatable :: wb(:, :)               ! per sub-face: g_v += wb(:, sf) u_b(sf)

contains

  ! bclose(sf): boundary sub-face whose state closes the contour (value at the sub-face centre)
  subroutine setup_derivatives(mesh, boundary_2d, num_procs, mpi_send_recv, bclose)
    type(mesh_type), intent(in) :: mesh
    logical, intent(in) :: boundary_2d
    integer, intent(in) :: num_procs
    type(mpi_send_recv_type), intent(inout) :: mpi_send_recv
    logical, intent(in), optional :: bclose(mesh%n_sub_faces)
    real(kind=DOUBLE), allocatable :: lc(:, :, :), okr(:, :), mom(:, :, :), m1(:, :)
    real(kind=DOUBLE) :: a(3), a2(3), m(3, 3), d(3), s, vol, r6(6, 6), dd(3, 6)
    integer(kind=ENTIER) :: v, i, j, k, c, se, sf, nd, nb
    logical :: inv_ok

    if (allocated(wg)) deallocate(wg, ok, okh, cl, wb, ev, rinv)
    b2d = boundary_2d
    nd = merge(2_ENTIER, 3_ENTIER, b2d)
    call cell_moments(mesh, mom, m1)
    allocate(wg(3, mesh%n_sub_elems), ok(mesh%n_vert), cl(mesh%n_sub_faces), wb(3, mesh%n_sub_faces))
    cl = .false.; wb = 0.0_DOUBLE
    if (present(bclose)) cl = bclose

    ! Green-Gauss on the sub-cells around v, then M^-1 so that the operator is exact for linear fields
    do v = 1, mesh%n_vert
      m = 0.0_DOUBLE; s = 0.0_DOUBLE; a2 = 0.0_DOUBLE
      do i = 1, mesh%vert(v)%n_sub_elems_neigh
        se = mesh%vert(v)%sub_elem_neigh(i)
        c = mesh%sub_elem(se)%mesh_elem
        a = 0.0_DOUBLE
        do j = 1, mesh%sub_elem(se)%n_sub_faces
          sf = mesh%sub_elem(se)%sub_face(j)
          if (mesh%sub_face(sf)%left_elem_neigh == c) then
            a = a + mesh%sub_face(sf)%area*mesh%sub_face(sf)%norm
          else
            a = a - mesh%sub_face(sf)%area*mesh%sub_face(sf)%norm
          end if
        end do
        wg(:, se) = a; a2 = a2 + a
        d = mesh%elem(c)%coord - mesh%vert(v)%coord
        do j = 1, 3
          m(:, j) = m(:, j) + a*d(j)
        end do
        s = s + norm2(a)
      end do
      nb = 0
      do i = 1, mesh%vert(v)%n_sub_faces_neigh
        sf = mesh%vert(v)%sub_face_neigh(i)
        if (.not. cl(sf)) cycle
        a = -mesh%sub_face(sf)%area*mesh%sub_face(sf)%norm
        wb(:, sf) = a; a2 = a2 + a
        d = xb(sf) - mesh%vert(v)%coord
        do j = 1, 3
          m(:, j) = m(:, j) + a*d(j)
        end do
        s = s + norm2(a); nb = nb + 1
      end do
      ! open contours (walls, outer ghost layer) are left out; in 2D the
      ! z faces of the layer close nothing, only the in-plane components are tested
      ok(v) = (.not. mesh%vert(v)%is_bound .or. nb > 0) .and. norm2(a2(1:nd)) < 1.0e-8_DOUBLE*s
      if (ok(v)) call inverse(nd, m(1:nd, 1:nd), ok(v))
      if (b2d) then
        m(3, :) = 0.0_DOUBLE; m(:, 3) = 0.0_DOUBLE
      end if
      do i = 1, mesh%vert(v)%n_sub_elems_neigh
        se = mesh%vert(v)%sub_elem_neigh(i)
        if (ok(v)) then
          wg(:, se) = matmul(m, wg(:, se))
        else
          wg(:, se) = 0.0_DOUBLE
        end if
      end do
      do i = 1, mesh%vert(v)%n_sub_faces_neigh
        sf = mesh%vert(v)%sub_face_neigh(i)
        if (.not. cl(sf)) cycle
        if (ok(v)) then
          wb(:, sf) = matmul(m, wb(:, sf))
        else
          wb(:, sf) = 0.0_DOUBLE
        end if
      end do
    end do
    allocate(okr(1, mesh%n_vert))
    okr(1, :) = merge(1.0_DOUBLE, 0.0_DOUBLE, ok)
    if (num_procs > 1) call mpi_memory_exchange_vert_data(mesh, mpi_send_recv, 1_ENTIER, okr)
    ok = okr(1, :) > 0.5_DOUBLE
    i = count(ok)
    if (num_procs > 1) call mpi_allreduce(MPI_IN_PLACE, i, 1, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, j)
    if (i == 0) error stop "setup_derivatives: no valid vertex (one-layer mesh without boundary_2d ?)"

    ! response of g_v to the cell averages of (x - x_v)_a (x - x_v)_b
    allocate(ev(3, 6, mesh%n_vert)); ev = 0.0_DOUBLE
    do v = 1, mesh%n_vert
      if (.not. ok(v)) cycle
      do k = 1, mesh%vert(v)%n_sub_elems_neigh
        se = mesh%vert(v)%sub_elem_neigh(k)
        c = mesh%sub_elem(se)%mesh_elem
        d = mesh%elem(c)%coord - mesh%vert(v)%coord
        do i = 1, 6
          ev(:, i, v) = ev(:, i, v) + wg(:, se)*(d(ia(i))*d(ib(i)) + d(ia(i))*m1(ib(i), c) &
            + d(ib(i))*m1(ia(i), c) + mom(ia(i), ib(i), c))
        end do
      end do
      do k = 1, mesh%vert(v)%n_sub_faces_neigh
        sf = mesh%vert(v)%sub_face_neigh(k)
        if (.not. cl(sf)) cycle
        d = xb(sf) - mesh%vert(v)%coord
        do i = 1, 6
          ev(:, i, v) = ev(:, i, v) + wb(:, sf)*d(ia(i))*d(ib(i))
        end do
      end do
      ev(:, 1:3, v) = 0.5_DOUBLE*ev(:, 1:3, v)
    end do
    if (num_procs > 1) call mpi_memory_exchange_vert_data(mesh, mpi_send_recv, 18_ENTIER, ev)
    deallocate(mom, m1)

    ! linear blend of a quadratic: g_c = grad u(x_c) + lc h
    allocate(lc(3, 6, mesh%n_elems)); lc = 0.0_DOUBLE
    do c = 1, mesh%n_elems
      vol = 0.0_DOUBLE
      do j = 1, mesh%elem(c)%n_sub_elems
        se = mesh%elem(c)%sub_elem(j)
        v = mesh%sub_elem(se)%mesh_vert
        if (.not. ok(v)) cycle
        lc(:, :, c) = lc(:, :, c) + mesh%sub_elem(se)%volume &
          *(shift6(mesh%vert(v)%coord - mesh%elem(c)%coord) + ev(:, :, v))
        vol = vol + mesh%sub_elem(se)%volume
      end do
      if (vol > 0.0_DOUBLE) lc(:, :, c) = lc(:, :, c)/vol
    end do
    if (num_procs > 1) call mpi_memory_exchange(mpi_send_recv, mesh%n_elems, 18_ENTIER, lc)

    ! Hessian at v from the blended gradients: h_computed = (I + K_v) h
    allocate(rinv(6, 6, mesh%n_vert), okh(mesh%n_vert)); rinv = 0.0_DOUBLE; okh = ok
    n_vert_r_singular = 0
    do v = 1, mesh%n_vert
      if (.not. ok(v)) cycle
      r6 = 0.0_DOUBLE
      do k = 1, mesh%vert(v)%n_sub_elems_neigh
        se = mesh%vert(v)%sub_elem_neigh(k)
        c = mesh%sub_elem(se)%mesh_elem
        do i = 1, 6
          r6(i, :) = r6(i, :) + 0.5_DOUBLE*(wg(ia(i), se)*lc(ib(i), :, c) + wg(ib(i), se)*lc(ia(i), :, c))
        end do
      end do
      ! the boundary sub-face takes the vertex gradient, i.e. off by H (x_v - x_b) + ev h
      do k = 1, mesh%vert(v)%n_sub_faces_neigh
        sf = mesh%vert(v)%sub_face_neigh(k)
        if (.not. cl(sf)) cycle
        dd = ev(:, :, v) + shift6(mesh%vert(v)%coord - xb(sf))
        do i = 1, 6
          r6(i, :) = r6(i, :) + 0.5_DOUBLE*(wb(ia(i), sf)*dd(ib(i), :) + wb(ib(i), sf)*dd(ia(i), :))
        end do
      end do
      if (b2d) then
        r6(3, :) = 0.0_DOUBLE; r6(5:6, :) = 0.0_DOUBLE
        r6(:, 3) = 0.0_DOUBLE; r6(:, 5:6) = 0.0_DOUBLE
      end if
      do i = 1, 6
        r6(i, i) = r6(i, i) + 1.0_DOUBLE
      end do
      call inverse(6_ENTIER, r6, inv_ok)
      if (.not. inv_ok) then
        if (.not. mesh%vert(v)%is_ghost) n_vert_r_singular = n_vert_r_singular + 1
        okh(v) = .false.
        r6 = 0.0_DOUBLE
        do i = 1, 6
          r6(i, i) = 1.0_DOUBLE
        end do
      end if
      rinv(:, :, v) = r6
    end do
    okr(1, :) = merge(1.0_DOUBLE, 0.0_DOUBLE, okh)
    if (num_procs > 1) call mpi_memory_exchange_vert_data(mesh, mpi_send_recv, 1_ENTIER, okr)
    okh = okr(1, :) > 0.5_DOUBLE
    deallocate(lc, okr)

  contains

    function xb(sf)
      integer(kind=ENTIER), intent(in) :: sf
      real(kind=DOUBLE) :: xb(3)
      xb = 0.5_DOUBLE*(mesh%vert(mesh%sub_face(sf)%mesh_vert)%coord + mesh%face(mesh%sub_face(sf)%mesh_face)%coord)
    end function xb
  end subroutine setup_derivatives

  ! u(nv, n_elems) cell averages, scale2 their squared reference scale (for the dimensionless indicator),
  ! ub(nv, n_sub_faces) the boundary states (read on the bclose sub-faces only).
  ! Without hess: linear-exact gradients (order 2). With hess: quadratic-exact gradients and Hessians.
  subroutine compute_derivatives(mesh, num_procs, mpi_send_recv, nv, u, scale2, ub, grad, grad_v, hess, hess_v)
    type(mesh_type), intent(in) :: mesh
    integer, intent(in) :: num_procs
    type(mpi_send_recv_type), intent(inout) :: mpi_send_recv
    integer(kind=ENTIER), intent(in) :: nv
    real(kind=DOUBLE), dimension(nv, mesh%n_elems), intent(in) :: u, scale2
    real(kind=DOUBLE), dimension(nv, mesh%n_sub_faces), intent(in) :: ub
    real(kind=DOUBLE), dimension(nv, 3, mesh%n_elems), intent(out) :: grad
    real(kind=DOUBLE), dimension(nv, 3, mesh%n_vert), intent(out) :: grad_v
    real(kind=DOUBLE), dimension(nv, 3, 3, mesh%n_elems), intent(out), optional :: hess
    real(kind=DOUBLE), dimension(nv, 3, 3, mesh%n_vert), intent(out), optional :: hess_v
    real(kind=DOUBLE), allocatable :: gl(:, :, :), h6(:, :, :), w(:, :)
    real(kind=DOUBLE) :: d(3), wi, den(nv), gn(nv, 3), hn(nv, 6), q(6)
    real(kind=DOUBLE) :: gc(nv, 3), hc(nv, 6), vc, bc(nv), sc(nv)
    integer(kind=ENTIER) :: v, c, j, i, k, se
    logical :: ho

    ho = present(hess)
    call node_gradient(mesh, nv, u, ub, grad_v)
    if (num_procs > 1) call mpi_memory_exchange_vert_data(mesh, mpi_send_recv, 3*nv, grad_v)

    allocate(h6(nv, 6, mesh%n_vert)); h6 = 0.0_DOUBLE
    if (ho) then
      allocate(gl(nv, 3, mesh%n_elems))
      call linear_blend(mesh, nv, grad_v, gl)
      if (num_procs > 1) call mpi_memory_exchange(mpi_send_recv, mesh%n_elems, 3*nv, gl)
      call node_hessian(mesh, nv, gl, grad_v, h6)
      if (num_procs > 1) call mpi_memory_exchange_vert_data(mesh, mpi_send_recv, 6*nv, h6)
      do v = 1, mesh%n_vert
        grad_v(:, :, v) = grad_v(:, :, v) - matmul(h6(:, :, v), transpose(ev(:, :, v)))
      end do
      deallocate(gl)
    end if

    if (der_bound0) then
      do v = 1, mesh%n_vert
        if (mesh%vert(v)%is_bound) grad_v(:, :, v) = 0.0_DOUBLE
      end do
    end if

    ! dimensionless smoothness indicator of each vertex, per variable
    allocate(w(nv, mesh%n_vert)); w = 0.0_DOUBLE
    do v = 1, mesh%n_vert
      if (.not. okh(v)) cycle
      gn = 0.0_DOUBLE
      do k = 1, mesh%vert(v)%n_sub_elems_neigh
        c = mesh%sub_elem(mesh%vert(v)%sub_elem_neigh(k))%mesh_elem
        d = mesh%elem(c)%coord - mesh%vert(v)%coord
        gn(:, 2) = gn(:, 2) + scale2(:, c)
        gn(:, 1) = gn(:, 1) + matmul(grad_v(:, :, v), d)**2
        do i = 1, nv
          gn(i, 3) = gn(i, 3) + sum((grad_v(i, :, v) + matmul(shift6(d), h6(i, :, v)))**2)
        end do
        if (der_beta == 'hess') then
          do i = 1, 6
            q(i) = merge(0.5_DOUBLE, 1.0_DOUBLE, ia(i) == ib(i))*d(ia(i))*d(ib(i))
          end do
          gn(:, 1) = gn(:, 1) + matmul(h6(:, :, v), q)**2
        end if
      end do
      w(:, v) = 1.0_DOUBLE/(der_eps + gn(:, 1)/max(gn(:, 2), tiny(1.0_DOUBLE)))**der_power
      if (der_common) w(:, v) = w(1, v)
      if (der_m6) then
        do i = 1, nv
          w(i, v) = mesh%vert(v)%volume/(1.0e-3_DOUBLE + norm2(grad_v(i, :, v)))**2
          ! order 3: rms gradient of the vertex quadratic over the neighbouring centroids
          if (der_beta == 'hess') w(i, v) = mesh%vert(v)%volume &
            /(1.0e-3_DOUBLE + sqrt(gn(i, 3)/mesh%vert(v)%n_sub_elems_neigh))**2
        end do
      end if
    end do

    ! blend of the vertex values brought back to the centroid (exact for a quadratic, whatever the weights)
    n_cells_no_vertex = 0
    do c = 1, mesh%n_elems
      den = 0.0_DOUBLE; gn = 0.0_DOUBLE; hn = 0.0_DOUBLE
      gc = 0.0_DOUBLE; hc = 0.0_DOUBLE; vc = 0.0_DOUBLE
      do j = 1, mesh%elem(c)%n_sub_elems
        se = mesh%elem(c)%sub_elem(j)
        v = mesh%sub_elem(se)%mesh_vert
        if (.not. okh(v)) cycle
        d = mesh%elem(c)%coord - mesh%vert(v)%coord
        do i = 1, nv
          wi = merge(w(i, v), mesh%sub_elem(se)%volume*w(i, v), der_m6)
          gn(i, :) = gn(i, :) + wi*(grad_v(i, :, v) + matmul(shift6(d), h6(i, :, v)))
          hn(i, :) = hn(i, :) + wi*h6(i, :, v)
          den(i) = den(i) + wi
          gc(i, :) = gc(i, :) + merge(mesh%vert(v)%volume, mesh%sub_elem(se)%volume, der_m6) &
            *(grad_v(i, :, v) + matmul(shift6(d), h6(i, :, v)))
          hc(i, :) = hc(i, :) + merge(mesh%vert(v)%volume, mesh%sub_elem(se)%volume, der_m6)*h6(i, :, v)
        end do
        vc = vc + merge(mesh%vert(v)%volume, mesh%sub_elem(se)%volume, der_m6)
      end do
      if (der_m6 .and. vc > 0.0_DOUBLE) then
        gc = gc/vc; hc = hc/vc
        wi = vc/(1.0e-3_DOUBLE + norm2(gc(1, :)))**2
        if (der_beta == 'hess') then
          bc(1) = 0.0_DOUBLE
          do j = 1, mesh%elem(c)%n_sub_elems
            d = mesh%vert(mesh%sub_elem(mesh%elem(c)%sub_elem(j))%mesh_vert)%coord - mesh%elem(c)%coord
            bc(1) = bc(1) + sum((gc(1, :) + matmul(shift6(d), hc(1, :)))**2)
          end do
          wi = vc/(1.0e-3_DOUBLE + sqrt(bc(1)/mesh%elem(c)%n_sub_elems))**2
        end if
        gn = gn + wi*gc; hn = hn + wi*hc; den = den + wi
      end if
      if (der_central .and. vc > 0.0_DOUBLE) then
        gc = gc/vc; hc = hc/vc; bc = 0.0_DOUBLE; sc = 0.0_DOUBLE
        do j = 1, mesh%elem(c)%n_sub_elems
          d = mesh%vert(mesh%sub_elem(mesh%elem(c)%sub_elem(j))%mesh_vert)%coord - mesh%elem(c)%coord
          bc = bc + matmul(gc, d)**2
          if (der_beta == 'hess') then
            do i = 1, 6
              q(i) = merge(0.5_DOUBLE, 1.0_DOUBLE, ia(i) == ib(i))*d(ia(i))*d(ib(i))
            end do
            bc = bc + matmul(hc, q)**2
          end if
          sc = sc + scale2(:, c)
        end do
        if (der_common) then; bc = bc(1); sc = sc(1); end if
        do i = 1, nv
          wi = vc/(der_eps + bc(i)/max(sc(i), tiny(1.0_DOUBLE)))**der_power
          gn(i, :) = gn(i, :) + wi*gc(i, :)
          hn(i, :) = hn(i, :) + wi*hc(i, :)
          den(i) = den(i) + wi
        end do
      end if
      if (den(1) <= 0.0_DOUBLE) then
        if (.not. mesh%elem(c)%is_ghost) n_cells_no_vertex = n_cells_no_vertex + 1
        grad(:, :, c) = 0.0_DOUBLE
        if (ho) hess(:, :, :, c) = 0.0_DOUBLE
        cycle
      end if
      do i = 1, nv
        grad(i, :, c) = gn(i, :)/den(i)
        if (ho) hess(i, :, :, c) = full3(hn(i, :)/den(i))
      end do
    end do
    if (num_procs > 1) call mpi_memory_exchange(mpi_send_recv, mesh%n_elems, 3*nv, grad)
    if (ho) then
      if (num_procs > 1) call mpi_memory_exchange(mpi_send_recv, mesh%n_elems, 9*nv, hess)
      do v = 1, mesh%n_vert
        do i = 1, nv
          hess_v(i, :, :, v) = full3(h6(i, :, v))
        end do
      end do
    end if
    deallocate(h6, w)
  end subroutine compute_derivatives

  subroutine node_gradient(mesh, nv, u, ub, gv)
    type(mesh_type), intent(in) :: mesh
    integer(kind=ENTIER), intent(in) :: nv
    real(kind=DOUBLE), intent(in) :: u(nv, mesh%n_elems), ub(nv, mesh%n_sub_faces)
    real(kind=DOUBLE), intent(out) :: gv(nv, 3, mesh%n_vert)
    integer(kind=ENTIER) :: v, k, a, se, sf
    gv = 0.0_DOUBLE
    do v = 1, mesh%n_vert
      if (.not. ok(v)) cycle
      do k = 1, mesh%vert(v)%n_sub_elems_neigh
        se = mesh%vert(v)%sub_elem_neigh(k)
        do a = 1, 3
          gv(:, a, v) = gv(:, a, v) + wg(a, se)*u(:, mesh%sub_elem(se)%mesh_elem)
        end do
      end do
      do k = 1, mesh%vert(v)%n_sub_faces_neigh
        sf = mesh%vert(v)%sub_face_neigh(k)
        if (.not. cl(sf)) cycle
        do a = 1, 3
          gv(:, a, v) = gv(:, a, v) + wb(a, sf)*ub(:, sf)
        end do
      end do
    end do
  end subroutine node_gradient

  ! sub-cell volume weighted mean of the vertex gradients
  subroutine linear_blend(mesh, nv, gv, gc)
    type(mesh_type), intent(in) :: mesh
    integer(kind=ENTIER), intent(in) :: nv
    real(kind=DOUBLE), intent(in) :: gv(nv, 3, mesh%n_vert)
    real(kind=DOUBLE), intent(out) :: gc(nv, 3, mesh%n_elems)
    real(kind=DOUBLE) :: vol
    integer(kind=ENTIER) :: c, j, se, v
    gc = 0.0_DOUBLE
    do c = 1, mesh%n_elems
      vol = 0.0_DOUBLE
      do j = 1, mesh%elem(c)%n_sub_elems
        se = mesh%elem(c)%sub_elem(j)
        v = mesh%sub_elem(se)%mesh_vert
        if (.not. ok(v)) cycle
        gc(:, :, c) = gc(:, :, c) + mesh%sub_elem(se)%volume*gv(:, :, v)
        vol = vol + mesh%sub_elem(se)%volume
      end do
      if (vol > 0.0_DOUBLE) gc(:, :, c) = gc(:, :, c)/vol
    end do
  end subroutine linear_blend

  ! symmetrised Green-Gauss derivative of the blended gradients (vertex gradient on the boundary), corrected by rinv
  subroutine node_hessian(mesh, nv, gc, gv, h6)
    type(mesh_type), intent(in) :: mesh
    integer(kind=ENTIER), intent(in) :: nv
    real(kind=DOUBLE), intent(in) :: gc(nv, 3, mesh%n_elems), gv(nv, 3, mesh%n_vert)
    real(kind=DOUBLE), intent(out) :: h6(nv, 6, mesh%n_vert)
    real(kind=DOUBLE) :: hc(nv, 6)
    integer(kind=ENTIER) :: v, k, i, c, se, sf
    h6 = 0.0_DOUBLE
    do v = 1, mesh%n_vert
      if (.not. ok(v)) cycle
      hc = 0.0_DOUBLE
      do k = 1, mesh%vert(v)%n_sub_elems_neigh
        se = mesh%vert(v)%sub_elem_neigh(k)
        c = mesh%sub_elem(se)%mesh_elem
        do i = 1, 6
          hc(:, i) = hc(:, i) + 0.5_DOUBLE*(wg(ia(i), se)*gc(:, ib(i), c) + wg(ib(i), se)*gc(:, ia(i), c))
        end do
      end do
      do k = 1, mesh%vert(v)%n_sub_faces_neigh
        sf = mesh%vert(v)%sub_face_neigh(k)
        if (.not. cl(sf)) cycle
        do i = 1, 6
          hc(:, i) = hc(:, i) + 0.5_DOUBLE*(wb(ia(i), sf)*gv(:, ib(i), v) + wb(ib(i), sf)*gv(:, ia(i), v))
        end do
      end do
      h6(:, :, v) = matmul(hc, transpose(rinv(:, :, v)))
    end do
  end subroutine node_hessian

  ! (H d) = shift6(d) h for h in 6 components
  pure function shift6(d) result(p)
    real(kind=DOUBLE), intent(in) :: d(3)
    real(kind=DOUBLE) :: p(3, 6)
    integer(kind=ENTIER) :: i
    p = 0.0_DOUBLE
    do i = 1, 6
      if (ia(i) == ib(i)) then
        p(ia(i), i) = d(ia(i))
      else
        p(ia(i), i) = d(ib(i)); p(ib(i), i) = d(ia(i))
      end if
    end do
  end function shift6

  pure function full3(h) result(m)
    real(kind=DOUBLE), intent(in) :: h(6)
    real(kind=DOUBLE) :: m(3, 3)
    integer(kind=ENTIER) :: i
    do i = 1, 6
      m(ia(i), ib(i)) = h(i); m(ib(i), ia(i)) = h(i)
    end do
  end function full3

  ! LAPACK inverse, refused if the reciprocal condition number is below 1e-12
  subroutine inverse(n, a, ok_n)
    integer(kind=ENTIER), intent(in) :: n
    real(kind=DOUBLE), intent(inout) :: a(n, n)
    logical, intent(out) :: ok_n
    real(kind=DOUBLE) :: anorm, rcond, work(4*n)
    real(kind=DOUBLE), external :: dlange
    integer(kind=ENTIER) :: ipiv(n), iwork(n), info
    anorm = dlange('1', n, n, a, n, work)
    call dgetrf(n, n, a, n, ipiv, info)
    ok_n = info == 0
    if (.not. ok_n) return
    call dgecon('1', n, a, n, anorm, rcond, work, iwork, info)
    ok_n = rcond > 1.0e-12_DOUBLE
    if (.not. ok_n) return
    call dgetri(n, a, n, ipiv, work, 4*n, info)
    ok_n = info == 0
  end subroutine inverse

  ! second and first moments of the cells about their centroids
  subroutine cell_moments(mesh, mom, m1)
    use quadrature_module, only: volume_quad_pts
    type(mesh_type), intent(in) :: mesh
    real(kind=DOUBLE), allocatable, intent(out) :: mom(:, :, :), m1(:, :)
    real(kind=DOUBLE), allocatable :: x(:, :), pts(:, :), wts(:)
    integer(kind=ENTIER) :: c, k, a, b, n
    allocate(mom(3, 3, mesh%n_elems), m1(3, mesh%n_elems)); mom = 0.0_DOUBLE; m1 = 0.0_DOUBLE
    do c = 1, mesh%n_elems
      n = mesh%elem(c)%n_vert
      if (n /= 4 .and. n /= 5 .and. n /= 6 .and. n /= 8) cycle
      allocate(x(3, n))
      do k = 1, n
        x(:, k) = mesh%vert(mesh%elem(c)%vert(k))%coord - mesh%elem(c)%coord
      end do
      call volume_quad_pts(n, x, 2_ENTIER, pts, wts)
      do b = 1, 3
        m1(b, c) = sum(wts*pts(b, :))/sum(wts)
        do a = 1, 3
          mom(a, b, c) = sum(wts*pts(a, :)*pts(b, :))/sum(wts)
        end do
      end do
      deallocate(x, pts, wts)
    end do
  end subroutine cell_moments
end module silvia_derivatives_module
