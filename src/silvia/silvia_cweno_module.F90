! CWENO P2 on the conservative variables: one P1 per vertex (cells around it) scattered to its cells, central P2 on
! the cells sharing a vertex with the cell. Cell polynomial: u_c + g.d + 1/2 (d.H.d - H:M_c), d = x - x_c.
! Fits in reference coordinates xi = L^(-1/2) V^T d, M_c = V L V^T (principal axes, unit second moment).
! A cell whose ring has no cell on one side along an axis (one layer normal to a wall) takes the mean central Hessian
! of the cells of its ring that have one, and fits g only (exact for quadratics).
! Weights lin/(1 + OI/eps)^p, OI = 12 |g|^2 + 156 |H|^2 in xi, eps = U^2 (l_c/L)^2 with U = rho, sqrt(2 rho rhoE), rhoE.
module silvia_cweno_module
  use precision_module
  use mesh_module
  use mpi_module
  use mpi
  use linear_solver_module, only: pseudo_inverse_lapack
  implicit none
  private
  public :: setup_cweno, cweno_derivatives, cell_polys_at_vertices

  real(kind=DOUBLE), public :: cw_lambda_central = 1.0e5_DOUBLE
  integer(kind=ENTIER), public :: cw_weight_power = 4
  real(kind=DOUBLE), allocatable, public :: cw_central_weight(:)

  ! central: pinv gives (g, H(pair_i, pair_j)) in xi from u_e - u_c, or g only, quad_cols then giving the mean of
  ! 1/2 (d.H.d - H:M_c) over cell e from the physical H(pair_i, pair_j)
  ! vertex: pinv gives the physical gradient from u_e
  type stencil
    integer(kind=ENTIER), allocatable :: cells(:)
    real(kind=DOUBLE), allocatable :: pinv(:, :), quad_cols(:, :)
  end type stencil
  type(stencil), allocatable :: central_st(:), vertex_st(:), hess_src(:)
  real(kind=DOUBLE), allocatable :: phys_to_ref(:, :, :), ref_to_phys(:, :, :), cell_len(:)
  integer(kind=ENTIER), allocatable :: n_vertex_p1(:), pair_i(:), pair_j(:)
  integer(kind=ENTIER) :: nd = 3, n_hess = 6
  real(kind=DOUBLE) :: domain_len = 1.0_DOUBLE
  logical :: ghost_sources = .false.

contains

  ! Builds once the central stencils, the Hessian sources of the wall cells and the vertex P1 stencils
  subroutine setup_cweno(mesh, b2d, mom, num_procs, mpi_send_recv)
    implicit none

    type(mesh_type), intent(in) :: mesh
    logical, intent(in) :: b2d
    real(kind=DOUBLE), intent(in) :: mom(:, :, :)
    integer, intent(in) :: num_procs
    type(mpi_send_recv_type), intent(inout) :: mpi_send_recv
    integer(kind=ENTIER) :: c, j, v, counts(3)
    real(kind=DOUBLE), allocatable :: own_hess(:)
    real(kind=DOUBLE) :: box(6)
    integer :: info, me, ierr

    nd = merge(2, 3, b2d); n_hess = nd*(nd + 1)/2
    if (b2d) then
      pair_i = (/1, 2, 1/); pair_j = (/1, 2, 2/)
    else
      pair_i = (/1, 2, 3, 1, 1, 2/); pair_j = (/1, 2, 3, 2, 3, 3/)
    end if
    box = -huge(1.0_DOUBLE)
    do v = 1, mesh%n_vert
      box = max(box, (/mesh%vert(v)%coord, -mesh%vert(v)%coord/))
    end do
    call MPI_ALLREDUCE(MPI_IN_PLACE, box, 6, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD, ierr)
    domain_len = maxval(box(1:nd) + box(4:3 + nd))

    allocate(central_st(mesh%n_elems), vertex_st(mesh%n_vert), hess_src(mesh%n_elems), cell_len(mesh%n_elems))
    allocate(phys_to_ref(nd, nd, mesh%n_elems), ref_to_phys(nd, nd, mesh%n_elems))
    allocate(n_vertex_p1(mesh%n_elems), cw_central_weight(mesh%n_elems), own_hess(mesh%n_elems))
    n_vertex_p1 = 0; cw_central_weight = 1.0_DOUBLE; own_hess = 0.0_DOUBLE; counts = 0
    do c = 1, mesh%n_elems
      call compute_transformations(mom(1:nd, 1:nd, c), phys_to_ref(:, :, c), ref_to_phys(:, :, c), info)
      cell_len(c) = sqrt(12.0_DOUBLE/nd*sum((/(mom(j, j, c), j = 1, nd)/)))
    end do

    do c = 1, mesh%n_elems
      if (mesh%elem(c)%is_ghost) cycle
      call fit_central(mesh, mom, c, phys_to_ref(:, :, c), pair_i, pair_j, central_st(c), info)
      if (allocated(central_st(c)%quad_cols)) then
        counts(1) = counts(1) + 1
      else
        own_hess(c) = 1.0_DOUBLE
      end if
      if (info /= 0) counts(2) = counts(2) + 1
    end do

    ! Hessian sources: the cells of the ring with their own Hessian (flags of the ghosts from their owners)
    if (num_procs > 1) call mpi_memory_exchange(mpi_send_recv, mesh%n_elems, 1_ENTIER, own_hess)
    ghost_sources = .false.
    do c = 1, mesh%n_elems
      if (mesh%elem(c)%is_ghost .or. .not. allocated(central_st(c)%quad_cols)) cycle
      hess_src(c)%cells = pack(central_st(c)%cells, own_hess(central_st(c)%cells) > 0.5_DOUBLE)
      ghost_sources = ghost_sources .or. any(mesh%elem(hess_src(c)%cells)%is_ghost)
    end do
    call MPI_ALLREDUCE(MPI_IN_PLACE, ghost_sources, 1, MPI_LOGICAL, MPI_LOR, MPI_COMM_WORLD, ierr)

    ! vertices of owned cells only (complete ring), lower vertices only in extruded 2d
    do v = 1, mesh%n_vert
      associate (cells => mesh%vert(v)%elem_neigh(1:mesh%vert(v)%n_elems_neigh))
        if (all(mesh%elem(cells)%is_ghost)) cycle
        if (b2d .and. mesh%vert(v)%coord(3) > mesh%elem(cells(1))%coord(3)) cycle
        call fit_vertex(mesh, v, nd, vertex_st(v), info)
        if (info /= 0) then
          counts(3) = counts(3) + 1; cycle
        end if
        n_vertex_p1(cells) = n_vertex_p1(cells) + 1
      end associate
    end do

    call MPI_ALLREDUCE(MPI_IN_PLACE, counts, 3, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, ierr)
    call MPI_COMM_RANK(MPI_COMM_WORLD, me, ierr)
    if (me == 0) print '(a,i8,a,i8,a,i8)', " CWENO P2: cells with a mean neighbour Hessian", counts(1), &
      "  central rank deficient", counts(2), "  vertices without P1", counts(3)
  end subroutine setup_cweno

  ! Least squares of the central P2 of cell c on its ring: mean of u - u_c over e = g.xi_e + 1/2 H:(M_e + xi_e xi_e - I)
  ! in reference coordinates; g only (quad_cols kept) if an axis has a neighbour on one side only
  subroutine fit_central(mesh, mom, c, phys_to_ref_c, pair_i, pair_j, st, info)
    implicit none

    type(mesh_type), intent(in) :: mesh
    real(kind=DOUBLE), intent(in) :: mom(:, :, :), phys_to_ref_c(:, :)
    integer(kind=ENTIER), intent(in) :: c, pair_i(:), pair_j(:)
    type(stencil), intent(out) :: st
    integer, intent(out) :: info
    real(kind=DOUBLE), allocatable :: rows(:, :)
    real(kind=DOUBLE) :: xe(size(phys_to_ref_c, 1)), q(size(phys_to_ref_c, 1), size(phys_to_ref_c, 1))
    integer(kind=ENTIER) :: i, k, e, nd, n_q

    nd = size(phys_to_ref_c, 1); n_q = size(pair_i)
    st%cells = mesh%elem(c)%neigh_by_vert
    allocate(rows(size(st%cells), nd + n_q))
    do i = 1, size(st%cells)
      e = st%cells(i)
      xe = matmul(phys_to_ref_c, mesh%elem(e)%coord(1:nd) - mesh%elem(c)%coord(1:nd))
      q = matmul(phys_to_ref_c, matmul(mom(1:nd, 1:nd, e), transpose(phys_to_ref_c)))
      do k = 1, nd
        q(:, k) = q(:, k) + xe*xe(k)
        q(k, k) = q(k, k) - 1.0_DOUBLE
      end do
      rows(i, 1:nd) = xe
      do k = 1, n_q
        rows(i, nd + k) = q(pair_i(k), pair_j(k))
      end do
      rows(i, nd + 1:2*nd) = 0.5_DOUBLE*rows(i, nd + 1:2*nd)
    end do
    if (all(maxval(rows(:, 1:nd), 1) >= 1.0_DOUBLE .and. minval(rows(:, 1:nd), 1) <= -1.0_DOUBLE)) then
      call pseudo_inverse_lapack(rows, st%pinv, info)
    else
      call pseudo_inverse_lapack(rows(:, 1:nd), st%pinv, info)
      allocate(st%quad_cols(n_q, size(st%cells)))
      do i = 1, size(st%cells)
        e = st%cells(i)
        xe = mesh%elem(e)%coord(1:nd) - mesh%elem(c)%coord(1:nd)
        q = mom(1:nd, 1:nd, e) - mom(1:nd, 1:nd, c)
        do k = 1, nd
          q(:, k) = q(:, k) + xe*xe(k)
        end do
        st%quad_cols(:, i) = (/(merge(0.5_DOUBLE, 1.0_DOUBLE, k <= nd)*q(pair_i(k), pair_j(k)), k = 1, n_q)/)
      end do
    end if
  end subroutine fit_central

  ! Least squares of the P1 of vertex v on the cells around it, giving the physical gradient
  subroutine fit_vertex(mesh, v, nd, st, info)
    implicit none

    type(mesh_type), intent(in) :: mesh
    integer(kind=ENTIER), intent(in) :: v, nd
    type(stencil), intent(out) :: st
    integer, intent(out) :: info
    real(kind=DOUBLE), allocatable :: dx(:, :), rows(:, :), rows_pinv(:, :)
    real(kind=DOUBLE) :: phys_to_ref(nd, nd), ref_to_phys(nd, nd)
    integer(kind=ENTIER) :: i, n

    st%cells = mesh%vert(v)%elem_neigh(1:mesh%vert(v)%n_elems_neigh)
    n = size(st%cells)
    allocate(dx(nd, n), rows(n, nd + 1))
    do i = 1, n
      dx(:, i) = mesh%elem(st%cells(i))%coord(1:nd) - mesh%vert(v)%coord(1:nd)
    end do
    call compute_transformations(matmul(dx, transpose(dx))/n, phys_to_ref, ref_to_phys, info)
    if (info /= 0) return
    rows(:, 1:nd) = transpose(matmul(phys_to_ref, dx)); rows(:, nd + 1) = 1.0_DOUBLE
    call pseudo_inverse_lapack(rows, rows_pinv, info)
    if (info == 0) st%pinv = matmul(transpose(phys_to_ref), rows_pinv(1:nd, :))
  end subroutine fit_vertex

  ! Cell gradients and Hessians: vertex P1, central P2, CWENO blend, one exchange of the final polynomials;
  ! weights lin/(1 + OI/eps)^p with OI = 12 |g|^2 + 156 |H|^2 in reference coordinates
  subroutine cweno_derivatives(mesh, u, grad, hess, num_procs, mpi_send_recv)
    implicit none

    type(mesh_type), intent(in) :: mesh
    real(kind=DOUBLE), intent(in) :: u(:, :)
    real(kind=DOUBLE), intent(inout) :: grad(:, :, :), hess(:, :, :, :)
    integer, intent(in) :: num_procs
    type(mpi_send_recv_type), intent(inout) :: mpi_send_recv
    real(kind=DOUBLE), allocatable :: cg(:, :, :), ch(:, :, :, :), eps_w(:, :)
    real(kind=DOUBLE), allocatable :: sum_g(:, :, :), sum_wg(:, :, :), sum_w(:, :)
    real(kind=DOUBLE), allocatable :: coef(:, :), du(:, :), poly(:, :)
    real(kind=DOUBLE) :: g(nd), h(nd, nd), oi, w_p1, w_central, w_total, lin_central, lin_vertex
    integer(kind=ENTIER) :: c, iv, v, j, k, n_var

    n_var = size(u, 1)
    allocate(cg(n_var, nd, mesh%n_elems), ch(n_var, 3, 3, mesh%n_elems), eps_w(n_var, mesh%n_elems))
    allocate(sum_g(n_var, nd, mesh%n_elems), sum_wg(n_var, nd, mesh%n_elems), sum_w(n_var, mesh%n_elems))
    do c = 1, mesh%n_elems
      eps_w(1, c) = u(1, c)**2
      eps_w(2:4, c) = 2.0_DOUBLE*u(1, c)*u(5, c)
      eps_w(5, c) = u(5, c)**2
      eps_w(:, c) = eps_w(:, c)*(cell_len(c)/domain_len)**2
    end do

    ! central P2 (physical g, H) of the cells with their own Hessian
    ch = 0.0_DOUBLE
    do c = 1, mesh%n_elems
      if (mesh%elem(c)%is_ghost .or. allocated(central_st(c)%quad_cols)) cycle
      du = u(:, central_st(c)%cells) - spread(u(:, c), 2, size(central_st(c)%cells))
      coef = matmul(central_st(c)%pinv, transpose(du))
      do iv = 1, n_var
        do k = 1, n_hess
          h(pair_i(k), pair_j(k)) = coef(nd + k, iv); h(pair_j(k), pair_i(k)) = coef(nd + k, iv)
        end do
        cg(iv, :, c) = matmul(transpose(phys_to_ref(:, :, c)), coef(1:nd, iv))
        ch(iv, 1:nd, 1:nd, c) = matmul(transpose(phys_to_ref(:, :, c)), matmul(h, phys_to_ref(:, :, c)))
      end do
    end do

    ! the others: mean Hessian of their sources, g fitted to the rest
    if (num_procs > 1 .and. ghost_sources) call mpi_memory_exchange(mpi_send_recv, mesh%n_elems, 9*n_var, ch)
    do c = 1, mesh%n_elems
      if (mesh%elem(c)%is_ghost .or. .not. allocated(central_st(c)%quad_cols)) cycle
      du = u(:, central_st(c)%cells) - spread(u(:, c), 2, size(central_st(c)%cells))
      do iv = 1, n_var
        if (size(hess_src(c)%cells) > 0) then
          ch(iv, :, :, c) = sum(ch(iv, :, :, hess_src(c)%cells), 3)/size(hess_src(c)%cells)
          du(iv, :) = du(iv, :) - matmul((/(ch(iv, pair_i(k), pair_j(k), c), k = 1, n_hess)/), central_st(c)%quad_cols)
        end if
        cg(iv, :, c) = matmul(transpose(phys_to_ref(:, :, c)), matmul(central_st(c)%pinv, du(iv, :)))
      end do
    end do

    ! vertex P1, scattered to the owned cells around with their weights
    sum_g = 0.0_DOUBLE; sum_wg = 0.0_DOUBLE; sum_w = 0.0_DOUBLE
    do v = 1, mesh%n_vert
      if (.not. allocated(vertex_st(v)%pinv)) cycle
      do iv = 1, n_var
        g = matmul(vertex_st(v)%pinv, u(iv, vertex_st(v)%cells))
        do j = 1, size(vertex_st(v)%cells)
          c = vertex_st(v)%cells(j)
          if (mesh%elem(c)%is_ghost) cycle
          oi = 12.0_DOUBLE*sum(matmul(g, ref_to_phys(:, :, c))**2)
          w_p1 = 1.0_DOUBLE/(1.0_DOUBLE + oi/eps_w(iv, c))**cw_weight_power
          sum_g(iv, :, c) = sum_g(iv, :, c) + g
          sum_wg(iv, :, c) = sum_wg(iv, :, c) + w_p1*g
          sum_w(iv, c) = sum_w(iv, c) + w_p1
        end do
      end do
    end do

    ! P_opt = (P2 - lin_vertex sum P1)/lin_central, then the weighted sum of P_opt and the P1
    grad = 0.0_DOUBLE; hess = 0.0_DOUBLE
    do c = 1, mesh%n_elems
      if (mesh%elem(c)%is_ghost) cycle
      lin_central = 1.0_DOUBLE; lin_vertex = 0.0_DOUBLE
      if (n_vertex_p1(c) > 0) then
        lin_central = 1.0_DOUBLE - 1.0_DOUBLE/cw_lambda_central
        lin_vertex = (1.0_DOUBLE - lin_central)/n_vertex_p1(c)
      end if
      cw_central_weight(c) = 1.0_DOUBLE
      do iv = 1, n_var
        g = (cg(iv, :, c) - lin_vertex*sum_g(iv, :, c))/lin_central
        h = ch(iv, 1:nd, 1:nd, c)/lin_central
        oi = 12.0_DOUBLE*sum(matmul(g, ref_to_phys(:, :, c))**2) &
          + 156.0_DOUBLE*sum(matmul(transpose(ref_to_phys(:, :, c)), matmul(h, ref_to_phys(:, :, c)))**2)
        w_central = lin_central/(1.0_DOUBLE + oi/eps_w(iv, c))**cw_weight_power
        w_total = w_central + lin_vertex*sum_w(iv, c)
        grad(iv, 1:nd, c) = (w_central*g + lin_vertex*sum_wg(iv, :, c))/w_total
        hess(iv, 1:nd, 1:nd, c) = w_central/w_total*h
        cw_central_weight(c) = min(cw_central_weight(c), w_central/w_total/lin_central)
      end do
    end do

    if (num_procs > 1) then
      allocate(poly(12*n_var, mesh%n_elems))
      poly(1:3*n_var, :) = reshape(grad, (/3*n_var, mesh%n_elems/))
      poly(3*n_var + 1:, :) = reshape(hess, (/9*n_var, mesh%n_elems/))
      call mpi_memory_exchange(mpi_send_recv, mesh%n_elems, 12*n_var, poly)
      grad = reshape(poly(1:3*n_var, :), shape(grad)); hess = reshape(poly(3*n_var + 1:, :), shape(hess))
    end if
  end subroutine cweno_derivatives

  ! Vertex gradients and Hessians: mean over the cells around the vertex of their polynomial derivatives at the vertex
  subroutine cell_polys_at_vertices(mesh, grad, hess, grad_p, hess_p)
    implicit none

    type(mesh_type), intent(in) :: mesh
    real(kind=DOUBLE), intent(in) :: grad(:, :, :), hess(:, :, :, :)
    real(kind=DOUBLE), intent(out) :: grad_p(:, :, :), hess_p(:, :, :, :)
    integer(kind=ENTIER) :: v, j, c, iv

    grad_p = 0.0_DOUBLE; hess_p = 0.0_DOUBLE
    do v = 1, mesh%n_vert
      do j = 1, mesh%vert(v)%n_elems_neigh
        c = mesh%vert(v)%elem_neigh(j)
        do iv = 1, size(grad, 1)
          grad_p(iv, :, v) = grad_p(iv, :, v) + grad(iv, :, c) &
            + matmul(hess(iv, :, :, c), mesh%vert(v)%coord - mesh%elem(c)%coord)
        end do
        hess_p(:, :, :, v) = hess_p(:, :, :, v) + hess(:, :, :, c)
      end do
      grad_p(:, :, v) = grad_p(:, :, v)/mesh%vert(v)%n_elems_neigh
      hess_p(:, :, :, v) = hess_p(:, :, :, v)/mesh%vert(v)%n_elems_neigh
    end do
  end subroutine cell_polys_at_vertices

  ! Transformations physical <-> reference coordinates (unit second moment along the principal axes of s = V L V^T)
  subroutine compute_transformations(s, phys_to_ref, ref_to_phys, info)
    implicit none

    real(kind=DOUBLE), intent(in) :: s(:, :)
    real(kind=DOUBLE), intent(out) :: phys_to_ref(:, :), ref_to_phys(:, :)
    integer, intent(out) :: info
    real(kind=DOUBLE) :: eig_vec(size(s, 1), size(s, 1)), eig_val(size(s, 1)), work(64)
    integer :: k, m

    m = size(s, 1); eig_vec = s
    call dsyev('V', 'U', m, eig_vec, m, eig_val, work, 64, info)
    if (info == 0 .and. eig_val(1) <= 1.0e-12_DOUBLE*eig_val(m)) info = 1
    if (info /= 0) return
    do k = 1, m
      phys_to_ref(k, :) = eig_vec(:, k)/sqrt(eig_val(k))
      ref_to_phys(:, k) = eig_vec(:, k)*sqrt(eig_val(k))
    end do
  end subroutine compute_transformations
end module silvia_cweno_module
