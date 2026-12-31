! Reconstructions of degree r = 1..6 of the conservative variables from the cell averages.
! In cell c the polynomial is stored by its Taylor coefficients at the centroid x_c,
!   P_c(x) = u_c + sum_a p_a (y^a - <y^a>_c), y = (x - x_c)/h_ref, 1 <= |a| <= r,
! so that its mean over c is u_c whatever p : poly(a, var, c), a = 1..nk.
module fastweno_recon_module
  use precision_module
  use mesh_module
  use mpi_module
  use fastweno_data_module
  implicit none

  ! set of stencils ; stencil s : cells(ptr(s):ptr(s+1)-1), its polynomial is pinv . u(cells) at x0(:, s) ;
  ! it is used by the cells served(rptr(s):rptr(s+1)-1), sorted by block
  type stencil_set
    integer(kind=ENTIER) :: n = 0, deg = 2, nk = 9
    integer(kind=ENTIER), allocatable :: ptr(:), cells(:), rptr(:), served(:), center(:)
    real(kind=DOUBLE), allocatable :: pinv(:, :), x0(:, :), len(:)
  end type stencil_set

  type(stencil_set) :: central    ! central(c) : the stencil of cell c (linear, cwenoz, weno)
  type(stencil_set) :: sectors    ! directional stencils, those of c are sec_ptr(c):sec_ptr(c+1)-1
  type(stencil_set) :: shared     ! crown, node
  type(stencil_set) :: ring       ! cnode : P1 on the cells touching the vertex, same numbering as shared
  integer(kind=ENTIER), allocatable :: sec_ptr(:)
  integer(kind=ENTIER), allocatable :: fptr(:), fneigh(:)   ! face neighbours
  real(kind=DOUBLE) :: h_ref = 1.0_DOUBLE, l_dom = 1.0_DOUBLE   ! largest cell size, size of the domain
  real(kind=DOUBLE), allocatable :: xc(:, :), mc(:, :), lc(:)  ! centroid, <y^a>_c, side of the cube with the inertia of c
  integer(kind=ENTIER), allocatable :: block_of(:)             ! blocks of cells sharing an expansion point
  real(kind=DOUBLE), allocatable :: x_block(:, :), spoly(:, :), acc(:, :, :)

  real(kind=DOUBLE), allocatable :: sig(:, :, :)   ! oi_ref_tet : OI = p . sig(:, :, c) p

  real(kind=DOUBLE), allocatable :: omega0(:, :)   ! diagnostic : weight of the central polynomial, stored when allocated

  type(mpi_send_recv_type) :: sr_face   ! exchange of the ghost cells sharing a face with an owned cell
  type(mpi_send_recv_type) :: sr_crown  ! exchange of the ghost cells whose stencil serves an owned cell

  logical :: full_rank = .true.   ! of the last least squares

  ! monomials
  integer(kind=ENTIER) :: nk = 9
  integer(kind=ENTIER), allocatable :: ex(:, :), ideg(:), mul_i(:), mul_d(:)  ! y^a = y^mul_i(a) y(mul_d(a))
  integer(kind=ENTIER) :: n_pair = 0
  integer(kind=ENTIER), allocatable :: pa(:), pb(:), pd(:)     ! change of centre : q_b += pc y^pd p_a
  real(kind=DOUBLE), allocatable :: pc(:)
  integer(kind=ENTIER) :: n_osc = 0
  integer(kind=ENTIER), allocatable :: oa(:), ob(:)            ! OI = sum oc p_oa p_ob
  real(kind=DOUBLE), allocatable :: oc(:)

contains
  subroutine init_reconstruction(mesh, me, num_procs, mpi_send_recv)
    use mpi
    implicit none
    type(mesh_type), intent(in) :: mesh
    integer(kind=ENTIER), intent(in) :: me, num_procs
    type(mpi_send_recv_type), intent(inout) :: mpi_send_recv
    real(kind=DOUBLE) :: t0, stat(4)
    integer :: mpi_ierr
    integer(kind=ENTIER) :: i, j, n_own
    logical, allocatable :: need(:)

    t0 = MPI_WTIME()
    call init_basis()
    call compute_cell_moments(mesh)
    call build_face_neigh(mesh)
    if (num_procs > 1) then
      allocate(need(mesh%n_elems))
      do i = 1, mesh%n_elems
        need(i) = .false.
        if (.not. mesh%elem(i)%is_ghost) cycle
        do j = fptr(i), fptr(i + 1) - 1
          if (.not. mesh%elem(fneigh(j))%is_ghost) need(i) = .true.
        end do
      end do
      call reduced_exchange(mpi_send_recv, need, sr_face)
    end if
    select case (recon_id)
    case (RECON_LINEAR)
      call build_central(mesh)
    case (RECON_CWENO, RECON_CWENOZ)
      call build_central(mesh)
      call build_sectors(mesh, 1)
      if (oi_ref_tet) call build_ref_tet_oi(mesh)
    case (RECON_WENO)
      call build_central(mesh)
      call build_sectors(mesh, degree)
    case (RECON_CROWN)
      call build_crown(mesh)
      if (num_procs > 1) then
        call mpi_memory_exchange(mpi_send_recv, mesh%n_elems, 1, shared%len)
        do i = 1, mesh%n_elems
          need(i) = mesh%elem(i)%is_ghost .and. shared%rptr(i + 1) > shared%rptr(i)
        end do
        call reduced_exchange(mpi_send_recv, need, sr_crown)
      end if
    case (RECON_NODE)
      call build_node(mesh)
    end select

    n_own = 0
    do i = 1, mesh%n_elems
      if (.not. mesh%elem(i)%is_ghost) n_own = n_own + 1
    end do
    ! number of least squares, of their coefficients, of (stencil, cell) pairs
    stat = (/real(n_own, DOUBLE), real(central%n + sectors%n + shared%n, DOUBLE), 0.0_DOUBLE, 0.0_DOUBLE/)
    if (allocated(central%pinv)) stat(3) = stat(3) + size(central%pinv)
    if (allocated(sectors%pinv)) stat(3) = stat(3) + size(sectors%pinv)
    if (allocated(shared%pinv)) stat(3) = stat(3) + size(shared%pinv)
    stat(4) = central%n + sectors%n
    if (shared%n > 0) stat(4) = size(shared%served)
    if (num_procs > 1) call MPI_ALLREDUCE(MPI_IN_PLACE, stat, 4, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD, mpi_ierr)
    if (me == 0) print '(a,a,a,i2,a,f8.3,a,f8.1,a,f7.2,a,f8.2)', " [recon] ", trim(recon), &
      " P", degree, " : least squares/cell", &
      stat(2)/stat(1), "  coefficients/cell", stat(3)/stat(1), "  candidates/cell", stat(4)/stat(1), &
      "  setup (s)", MPI_WTIME() - t0
  end subroutine init_reconstruction

  subroutine init_basis()
    implicit none
    integer(kind=ENTIER) :: n, i, j, k, a, b, d, l, e(3)
    real(kind=DOUBLE) :: c, f

    if (allocated(ex)) deallocate(ex, ideg, mul_i, mul_d, pa, pb, pd, pc, oa, ob, oc)
    nk = n_monomials(degree)
    allocate(ex(3, 0:nk), ideg(0:nk), mul_i(nk), mul_d(nk))
    ex(:, 0) = 0; ideg(0) = 0; a = 0
    do n = 1, degree
      do i = n, 0, -1
        do j = n - i, merge(n - i, 0, ndim == 2), -1
          a = a + 1; ex(:, a) = (/i, j, n - i - j/); ideg(a) = n
          do d = 1, 3
            if (ex(d, a) > 0) exit
          end do
          e = ex(:, a); e(d) = e(d) - 1
          mul_i(a) = find(e); mul_d(a) = d
        end do
      end do
    end do
    allocate(pa(1000), pb(1000), pd(1000), pc(1000)); n_pair = 0
    do b = 1, nk
      do a = b + 1, nk
        e = ex(:, a) - ex(:, b)
        if (minval(e) < 0) cycle
        n_pair = n_pair + 1
        pa(n_pair) = a; pb(n_pair) = b; pd(n_pair) = find(e)
        pc(n_pair) = binom(ex(1, a), ex(1, b))*binom(ex(2, a), ex(2, b))*binom(ex(3, a), ex(3, b))
      end do
    end do
    ! OI = sum_{|b| >= 1} L^{2|b|} < (D^b P)^2 > over a cube of side L, coefficients scaled by L^|a|
    allocate(oa(nk*nk), ob(nk*nk), oc(nk*nk)); n_osc = 0
    do a = 1, nk
      do b = a, nk
        c = 0.0_DOUBLE
        do i = 0, min(ex(1, a), ex(1, b))
          do j = 0, min(ex(2, a), ex(2, b))
            do k = 0, min(ex(3, a), ex(3, b))
              if (i + j + k == 0) cycle
              e = (/i, j, k/); f = 1.0_DOUBLE
              do d = 1, 3
                l = ex(d, a) + ex(d, b) - 2*e(d)
                if (mod(l, 2) == 1) f = 0.0_DOUBLE
                f = f*fall(ex(d, a), e(d))*fall(ex(d, b), e(d))*0.5_DOUBLE**l/(l + 1)
              end do
              c = c + f
            end do
          end do
        end do
        if (c == 0.0_DOUBLE) cycle
        n_osc = n_osc + 1
        oa(n_osc) = a; ob(n_osc) = b; oc(n_osc) = merge(c, 2.0_DOUBLE*c, a == b)
      end do
    end do
  contains
    integer(kind=ENTIER) function find(e)
      integer(kind=ENTIER), intent(in) :: e(3)
      do find = 0, nk
        if (all(ex(:, find) == e)) return
      end do
    end function find
    real(kind=DOUBLE) function binom(n, k)
      integer(kind=ENTIER), intent(in) :: n, k
      binom = fall(n, k)/fall(k, k)
    end function binom
    real(kind=DOUBLE) function fall(n, k)   ! n (n-1) ... (n-k+1)
      integer(kind=ENTIER), intent(in) :: n, k
      integer(kind=ENTIER) :: q
      fall = 1.0_DOUBLE
      do q = 0, k - 1
        fall = fall*(n - q)
      end do
    end function fall
  end subroutine init_basis

  ! y^a, 0 <= a <= n
  pure subroutine monomials(y, n, m)
    implicit none
    real(kind=DOUBLE), intent(in) :: y(3)
    integer(kind=ENTIER), intent(in) :: n
    real(kind=DOUBLE), intent(out) :: m(0:n)
    integer(kind=ENTIER) :: a
    m(0) = 1.0_DOUBLE
    do a = 1, n
      m(a) = m(mul_i(a))*y(mul_d(a))
    end do
  end subroutine monomials

  ! centroid and moments, exact : Gauss points in the tetrahedra (face triangle, centroid)
  subroutine compute_cell_moments(mesh)
    use mpi
    implicit none
    type(mesh_type), intent(in) :: mesh
    integer(kind=ENTIER) :: i, q
    integer :: mpi_ierr
    real(kind=DOUBLE), allocatable :: pts(:, :), wts(:)
    real(kind=DOUBLE) :: m(0:nk), s(0:nk), r2, box(6)

    allocate(xc(3, mesh%n_elems), mc(nk, mesh%n_elems), lc(mesh%n_elems))
    h_ref = 0.0_DOUBLE   ! common to all the ranks : the coefficients are exchanged
    do i = 1, mesh%n_elems
      h_ref = max(h_ref, mesh%elem(i)%volume**(1.0_DOUBLE/ndim))
    end do
    call MPI_ALLREDUCE(MPI_IN_PLACE, h_ref, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD, mpi_ierr)
    box = -huge(1.0_DOUBLE)     ! largest side of the bounding box of the mesh
    do i = 1, mesh%n_vert
      box(1:3) = max(box(1:3), mesh%vert(i)%coord); box(4:6) = max(box(4:6), -mesh%vert(i)%coord)
    end do
    call MPI_ALLREDUCE(MPI_IN_PLACE, box, 6, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD, mpi_ierr)
    l_dom = maxval(box(1:3) + box(4:6))
    do i = 1, mesh%n_elems
      xc(:, i) = mesh%elem(i)%coord
      call cell_points(mesh, i, (max(degree, 2) + 4)/2, pts, wts)
      s = 0.0_DOUBLE; r2 = 0.0_DOUBLE
      do q = 1, size(wts)
        call monomials((pts(:, q) - xc(:, i))/h_ref, nk, m)
        s = s + wts(q)*m
        r2 = r2 + wts(q)*sum((pts(:, q) - xc(:, i))**2)
      end do
      mc(:, i) = s(1:)/s(0)
      lc(i) = sqrt(12.0_DOUBLE/ndim*r2/s(0))   ! cube (square) of side L : <r^2> = ndim L^2/12
    end do
  end subroutine compute_cell_moments

  ! n^3 collapsed Gauss points (exact for degree 2n - 3) in each tetrahedron (face triangle, centroid) of cell i
  subroutine cell_points(mesh, i, n, pts, wts)
    implicit none
    type(mesh_type), intent(in) :: mesh
    integer(kind=ENTIER), intent(in) :: i, n
    real(kind=DOUBLE), allocatable, intent(out) :: pts(:, :), wts(:)
    integer(kind=ENTIER) :: j, k, kp, f, nt, a, b, c, q
    real(kind=DOUBLE) :: g(n), w(n), e(3, 3), v, x0(3), r, s, t

    call gauss(n, g, w)
    if (ndim == 2) then   ! triangles (edge, centroid)
      allocate(pts(3, mesh%elem(i)%n_faces*n**2), wts(mesh%elem(i)%n_faces*n**2)); q = 0
      do j = 1, mesh%elem(i)%n_faces
        f = mesh%elem(i)%face(j)
        x0 = mesh%elem(i)%coord
        e(:, 1) = mesh%vert(mesh%face(f)%vert(1))%coord - x0
        e(:, 2) = mesh%vert(mesh%face(f)%vert(2))%coord - x0
        v = dot_product(mesh%face(f)%coord - x0, mesh%face(f)%norm)*mesh%face(f)%area
        if (mesh%face(f)%left_neigh /= i) v = -v
        do a = 1, n
          do b = 1, n
            r = g(a); s = g(b)*(1.0_DOUBLE - r)
            q = q + 1
            pts(:, q) = x0 + r*e(:, 1) + s*e(:, 2)
            wts(q) = v*w(a)*w(b)*(1.0_DOUBLE - r)
          end do
        end do
      end do
      return
    end if
    nt = 0
    do j = 1, mesh%elem(i)%n_faces
      nt = nt + mesh%face(mesh%elem(i)%face(j))%n_vert
      if (mesh%face(mesh%elem(i)%face(j))%n_vert == 3) nt = nt - 2
    end do
    allocate(pts(3, nt*n**3), wts(nt*n**3)); q = 0
    do j = 1, mesh%elem(i)%n_faces
      f = mesh%elem(i)%face(j)
      do k = 1, merge(1, mesh%face(f)%n_vert, mesh%face(f)%n_vert == 3)
        kp = 1 + mod(k, mesh%face(f)%n_vert)
        x0 = mesh%elem(i)%coord
        e(:, 1) = mesh%vert(mesh%face(f)%vert(k))%coord - x0
        e(:, 2) = mesh%vert(mesh%face(f)%vert(kp))%coord - x0
        e(:, 3) = mesh%face(f)%coord - x0
        if (mesh%face(f)%n_vert == 3) e(:, 3) = mesh%vert(mesh%face(f)%vert(3))%coord - x0
        v = e(1, 1)*(e(2, 2)*e(3, 3) - e(3, 2)*e(2, 3)) - e(2, 1)*(e(1, 2)*e(3, 3) - e(3, 2)*e(1, 3)) &
          + e(3, 1)*(e(1, 2)*e(2, 3) - e(2, 2)*e(1, 3))
        if (mesh%face(f)%left_neigh /= i) v = -v
        do a = 1, n
          do b = 1, n
            do c = 1, n
              r = g(a); s = g(b)*(1.0_DOUBLE - r); t = g(c)*(1.0_DOUBLE - r - s)
              q = q + 1
              pts(:, q) = x0 + r*e(:, 1) + s*e(:, 2) + t*e(:, 3)
              wts(q) = v*w(a)*w(b)*w(c)*(1.0_DOUBLE - r)*(1.0_DOUBLE - r - s)
            end do
          end do
        end do
      end do
    end do
  end subroutine cell_points

  ! Gauss-Legendre on [0, 1]
  pure subroutine gauss(n, x, w)
    implicit none
    integer(kind=ENTIER), intent(in) :: n
    real(kind=DOUBLE), intent(out) :: x(n), w(n)
    integer(kind=ENTIER) :: i, k, it
    real(kind=DOUBLE) :: z, p0, p1, p2, dp
    do i = 1, n
      z = cos(pi*(i - 0.25_DOUBLE)/(n + 0.5_DOUBLE)); dp = 1.0_DOUBLE
      do it = 1, 50
        p0 = 1.0_DOUBLE; p1 = z
        do k = 2, n
          p2 = ((2*k - 1)*z*p1 - (k - 1)*p0)/k; p0 = p1; p1 = p2
        end do
        dp = n*(z*p1 - p0)/(z*z - 1.0_DOUBLE)
        z = z - p1/dp
      end do
      x(i) = 0.5_DOUBLE*(1.0_DOUBLE - z); w(i) = 1.0_DOUBLE/((1.0_DOUBLE - z*z)*dp*dp)
    end do
  end subroutine gauss

  ! exchange restricted to the ghost cells with need = .true. : each rank tells the owners which ones it keeps
  subroutine reduced_exchange(sr, need, out)
    use mpi
    implicit none
    type(mpi_send_recv_type), intent(in) :: sr
    logical, intent(in) :: need(:)
    type(mpi_send_recv_type), intent(out) :: out
    type(mpi_elems_type), allocatable :: rk(:), sk(:)   ! elem_id = 1 for the cells kept
    integer, allocatable :: req(:)
    integer(kind=ENTIER) :: i, n
    integer :: mpi_ierr

    n = sr%n_mpi_recv_neigh
    allocate(rk(n), sk(sr%n_mpi_send_neigh), req(n + sr%n_mpi_send_neigh))
    do i = 1, n
      associate (a => sr%mpi_recv_neigh(i))
        rk(i)%elem_id = merge(1_ENTIER, 0_ENTIER, need(a%elem_id(1:a%n_elems)))
        call MPI_ISEND(rk(i)%elem_id, a%n_elems, MPI_INTEGER, a%partition_id, 77, MPI_COMM_WORLD, req(i), mpi_ierr)
      end associate
    end do
    do i = 1, sr%n_mpi_send_neigh
      associate (a => sr%mpi_send_neigh(i))
        allocate(sk(i)%elem_id(a%n_elems))
        call MPI_IRECV(sk(i)%elem_id, a%n_elems, MPI_INTEGER, a%partition_id, 77, MPI_COMM_WORLD, req(n + i), mpi_ierr)
      end associate
    end do
    call MPI_WAITALL(size(req), req, MPI_STATUSES_IGNORE, mpi_ierr)
    call restrict(sr%mpi_send_neigh, sk, out%n_mpi_send_neigh, out%mpi_send_neigh)
    call restrict(sr%mpi_recv_neigh, rk, out%n_mpi_recv_neigh, out%mpi_recv_neigh)
    allocate(out%mpi_reqsend(out%n_mpi_send_neigh), out%mpi_reqrecv(out%n_mpi_recv_neigh))
    allocate(out%mpi_sendstat(MPI_STATUS_SIZE, out%n_mpi_send_neigh))
    allocate(out%mpi_recvstat(MPI_STATUS_SIZE, out%n_mpi_recv_neigh))
  contains
    subroutine restrict(a, keep, m, b)
      type(mpi_elems_type), intent(in) :: a(:), keep(:)
      integer(kind=ENTIER), intent(out) :: m
      type(mpi_elems_type), allocatable, intent(out) :: b(:)
      integer(kind=ENTIER) :: j
      allocate(b(size(a))); m = 0
      do j = 1, size(a)
        if (all(keep(j)%elem_id == 0)) cycle
        m = m + 1
        b(m)%elem_id = pack(a(j)%elem_id(1:a(j)%n_elems), keep(j)%elem_id == 1)
        b(m)%partition_id = a(j)%partition_id; b(m)%n_elems = size(b(m)%elem_id)
      end do
    end subroutine restrict
  end subroutine reduced_exchange

  subroutine build_face_neigh(mesh)
    implicit none
    type(mesh_type), intent(in) :: mesh
    integer(kind=ENTIER) :: f, l, r, i
    integer(kind=ENTIER), allocatable :: pos(:)

    allocate(fptr(mesh%n_elems + 1)); fptr = 0
    do f = 1, mesh%n_faces
      l = mesh%face(f)%left_neigh; r = mesh%face(f)%right_neigh
      if (r <= 0) cycle
      fptr(l + 1) = fptr(l + 1) + 1; fptr(r + 1) = fptr(r + 1) + 1
    end do
    fptr(1) = 1
    do i = 1, mesh%n_elems
      fptr(i + 1) = fptr(i + 1) + fptr(i)
    end do
    allocate(fneigh(fptr(mesh%n_elems + 1) - 1), pos(mesh%n_elems)); pos = fptr(1:mesh%n_elems)
    do f = 1, mesh%n_faces
      l = mesh%face(f)%left_neigh; r = mesh%face(f)%right_neigh
      if (r <= 0) cycle
      fneigh(pos(l)) = r; pos(l) = pos(l) + 1
      fneigh(pos(r)) = l; pos(r) = pos(r) + 1
    end do
  end subroutine build_face_neigh

  ! adds one face layer to list(1:n) ; the last layer is list(n0+1:n), sorted by distance to x0
  subroutine add_layer(list, n0, n, mark, x0)
    implicit none
    integer(kind=ENTIER), allocatable, intent(inout) :: list(:)
    integer(kind=ENTIER), intent(inout) :: n0, n
    logical, intent(inout) :: mark(:)
    real(kind=DOUBLE), intent(in) :: x0(3)
    integer(kind=ENTIER) :: i, k, c, m, j, tmp
    integer(kind=ENTIER), allocatable :: big(:)

    m = n
    do i = n0 + 1, n
      do k = fptr(list(i)), fptr(list(i) + 1) - 1
        c = fneigh(k)
        if (mark(c)) cycle
        mark(c) = .true.
        if (m == size(list)) then
          allocate(big(2*m)); big(1:m) = list(1:m); call move_alloc(big, list)
        end if
        m = m + 1; list(m) = c
      end do
    end do
    n0 = n; n = m
    do i = n0 + 2, n   ! insertion sort
      tmp = list(i); j = i - 1
      do while (j > n0)
        if (sum((xc(:, list(j)) - x0)**2) <= sum((xc(:, tmp) - x0)**2)*(1.0_DOUBLE + 1e-10_DOUBLE)) exit
        list(j + 1) = list(j); j = j - 1
      end do
      list(j + 1) = tmp
    end do
  end subroutine add_layer

  ! appends a stencil : least squares of degree st%deg, the mean of cell ic is exact if ic > 0
  subroutine push_stencil(st, ic, x0, list, n)
    implicit none
    type(stencil_set), intent(inout) :: st
    integer(kind=ENTIER), intent(in) :: ic, n, list(n)
    real(kind=DOUBLE), intent(in) :: x0(3)
    real(kind=DOUBLE) :: a(n, st%nk + 1), ap(st%nk + 1, n), w(n), m(0:nk), rad
    integer(kind=ENTIER) :: k, j, nd, p0

    nd = st%nk; rad = 0.0_DOUBLE
    do k = 1, n
      rad = max(rad, norm2(xc(:, list(k)) - x0)/h_ref)
    end do
    do k = 1, n
      call cell_mean(list(k), x0, nd, m)
      if (ic > 0) m(1:nd) = m(1:nd) - mc(1:nd, ic)
      do j = 1, nd
        a(k, j) = m(j)/rad**ideg(j)
      end do
      a(k, nd + 1) = 1.0_DOUBLE
      w(k) = 1.0_DOUBLE
      if (ls_power > 0.0_DOUBLE .and. list(k) /= ic) &
        w(k) = (norm2(xc(:, list(k)) - x0)/(h_ref*rad))**(-ls_power)
      a(k, :) = w(k)*a(k, :)
    end do
    if (ic > 0) then   ! list(1) = ic, unknowns without the constant
      call pseudo_inverse(n - 1, nd, a(2:n, 1:nd), ap(1:nd, 2:n))
      do k = 2, n
        ap(1:nd, k) = ap(1:nd, k)*w(k)
      end do
      ap(1:nd, 1) = -sum(ap(1:nd, 2:n), dim=2)
    else
      call pseudo_inverse(n, nd + 1, a, ap)
      do k = 1, n
        ap(1:nd, k) = ap(1:nd, k)*w(k)
      end do
    end if
    do j = 1, nd
      ap(j, :) = ap(j, :)/rad**ideg(j)
    end do

    call new_stencil(st, ic, x0)
    p0 = st%ptr(st%n)
    do while (p0 + n - 1 > size(st%cells))
      call grow_i(st%cells); call grow_r2(st%pinv)
    end do
    st%cells(p0:p0 + n - 1) = list
    st%pinv(:, p0:p0 + n - 1) = ap(1:nd, :)
    st%ptr(st%n + 1) = p0 + n
  end subroutine push_stencil

  ! an empty one
  subroutine new_stencil(st, ic, x0)
    implicit none
    type(stencil_set), intent(inout) :: st
    integer(kind=ENTIER), intent(in) :: ic
    real(kind=DOUBLE), intent(in) :: x0(3)
    if (.not. allocated(st%ptr)) then
      allocate(st%ptr(1024), st%cells(16384), st%pinv(st%nk, 16384), st%x0(3, 1024), st%len(1024), st%center(1024))
      st%ptr(1) = 1
    end if
    if (st%n + 2 > size(st%ptr)) then
      call grow_i(st%ptr); call grow_i(st%center); call grow_r2(st%x0); call grow_r1(st%len)
    end if
    st%n = st%n + 1
    st%ptr(st%n + 1) = st%ptr(st%n)
    st%x0(:, st%n) = x0; st%center(st%n) = ic; st%len(st%n) = 0.0_DOUBLE
  end subroutine new_stencil

  ! means over cell c of the monomials centred at x0, 0 <= a <= n
  pure subroutine cell_mean(c, x0, n, m)
    implicit none
    integer(kind=ENTIER), intent(in) :: c, n
    real(kind=DOUBLE), intent(in) :: x0(3)
    real(kind=DOUBLE), intent(out) :: m(0:nk)
    real(kind=DOUBLE) :: d(0:nk)
    integer(kind=ENTIER) :: k
    call monomials((xc(:, c) - x0)/h_ref, nk, d)
    m = d
    m(1:nk) = m(1:nk) + mc(:, c)      ! b = 0 and b = a in sum_b C(a, b) d^(a-b) <y^b>
    do k = 1, n_pair
      if (pa(k) <= n) m(pa(k)) = m(pa(k)) + pc(k)*d(pd(k))*mc(pb(k), c)
    end do
  end subroutine cell_mean

  subroutine shrink(st)
    implicit none
    type(stencil_set), intent(inout) :: st
    if (st%n == 0) return
    st%cells = st%cells(1:st%ptr(st%n + 1) - 1)
    st%pinv = st%pinv(:, 1:st%ptr(st%n + 1) - 1)
    st%ptr = st%ptr(1:st%n + 1); st%x0 = st%x0(:, 1:st%n); st%len = st%len(1:st%n); st%center = st%center(1:st%n)
  end subroutine shrink

  subroutine grow_i(a)
    implicit none
    integer(kind=ENTIER), allocatable, intent(inout) :: a(:)
    integer(kind=ENTIER), allocatable :: b(:)
    allocate(b(2*size(a))); b(1:size(a)) = a; call move_alloc(b, a)
  end subroutine grow_i

  subroutine grow_r1(a)
    implicit none
    real(kind=DOUBLE), allocatable, intent(inout) :: a(:)
    real(kind=DOUBLE), allocatable :: b(:)
    allocate(b(2*size(a))); b(1:size(a)) = a; call move_alloc(b, a)
  end subroutine grow_r1

  subroutine grow_r2(a)
    implicit none
    real(kind=DOUBLE), allocatable, intent(inout) :: a(:, :)
    real(kind=DOUBLE), allocatable :: b(:, :)
    allocate(b(size(a, 1), 2*size(a, 2))); b(:, 1:size(a, 2)) = a; call move_alloc(b, a)
  end subroutine grow_r2

  ! by QR ; by SVD without the singular values below 1e-8 smax when the stencil does not see all directions
  subroutine pseudo_inverse(m, n, a, ap)
    implicit none
    integer(kind=ENTIER), intent(in) :: m, n
    real(kind=DOUBLE), intent(in) :: a(m, n)
    real(kind=DOUBLE), intent(out) :: ap(n, m)
    real(kind=DOUBLE) :: b(m, n), s(min(m, n)), u(m, min(m, n)), vt(min(m, n), n), work(64*(m + n) + 400), dmin, dmax
    integer :: info, k, l

    full_rank = .true.
    if (m >= n) then
      b = a
      call dgeqrf(m, n, b, m, s, work, size(work), info)
      dmin = huge(1.0_DOUBLE); dmax = 0.0_DOUBLE
      do k = 1, n
        dmin = min(dmin, abs(b(k, k))); dmax = max(dmax, abs(b(k, k)))
      end do
      if (info == 0 .and. dmin > 1e-6_DOUBLE*dmax) then
        u = b
        call dorgqr(m, n, n, u, m, s, work, size(work), info)
        ap = transpose(u)
        call dtrtrs('U', 'N', 'N', n, m, b, m, ap, n, info)
        if (info == 0) return
      end if
    end if
    b = a; l = min(m, n)
    call dgesvd('S', 'S', m, n, b, m, s, u, m, vt, l, work, size(work), info)
    if (info /= 0) then
      print *, "ERROR: dgesvd info =", info
      error stop
    end if
    do k = 1, l
      if (s(k) > 1e-8_DOUBLE*s(1)) then
        u(:, k) = u(:, k)/s(k)
      else
        full_rank = .false.
        u(:, k) = 0.0_DOUBLE
      end if
    end do
    if (l < n) full_rank = .false.
    ap = matmul(transpose(vt), transpose(u))
  end subroutine pseudo_inverse

  ! 2K neighbours, by layers then by distance
  subroutine build_central(mesh)
    implicit none
    type(mesh_type), intent(in) :: mesh
    integer(kind=ENTIER) :: c, n0, n, np
    integer(kind=ENTIER), allocatable :: list(:)
    logical, allocatable :: mark(:)

    central%deg = degree; central%nk = nk
    allocate(list(256), mark(mesh%n_elems)); mark = .false.
    do c = 1, mesh%n_elems
      if (mesh%elem(c)%is_ghost) then  ! keeps the numbering central(c) = cell c
        call new_stencil(central, c, xc(:, c))
        cycle
      end if
      list(1) = c; mark(c) = .true.; n0 = 0; n = 1
      do while (n < 2*nk + 1)
        np = n
        call add_layer(list, n0, n, mark, xc(:, c))
        if (n == np) exit
      end do
      np = min(n, 2*nk + 1)
      do while (np < n)   ! ties are all kept : the stencil does not depend on the numbering
        if (.not. same_distance(c, list(np), list(np + 1))) exit
        np = np + 1
      end do
      call push_stencil(central, c, xc(:, c), list, np)
      mark(list(1:n)) = .false.
    end do
    call shrink(central)
  end subroutine build_central

  pure logical function same_distance(c, a, b)
    implicit none
    integer(kind=ENTIER), intent(in) :: c, a, b
    real(kind=DOUBLE) :: da, db
    da = norm2(xc(:, a) - xc(:, c)); db = norm2(xc(:, b) - xc(:, c))
    same_distance = abs(da - db) <= 1e-4_DOUBLE*max(da, db)
  end function same_distance

  ! one stencil per face : the 2K first cells in the cone (centroid, face)
  subroutine build_sectors(mesh, deg)
    implicit none
    type(mesh_type), intent(in) :: mesh
    integer(kind=ENTIER), intent(in) :: deg
    integer(kind=ENTIER) :: ndof, c, n0, n, np, j, k, ns, il, max_layers, n_max
    integer(kind=ENTIER), allocatable :: list(:), sel(:)
    logical, allocatable :: mark(:)

    ndof = n_monomials(deg)
    sectors%deg = deg; sectors%nk = ndof
    max_layers = merge(4, 4*deg, deg == 1)
    n_max = merge(ndof + 1, 2*ndof + 1, sector_interp)
    allocate(list(256), sel(4*ndof + 8), mark(mesh%n_elems), sec_ptr(mesh%n_elems + 1)); mark = .false.
    do c = 1, mesh%n_elems
      sec_ptr(c) = sectors%n + 1
      if (mesh%elem(c)%is_ghost) cycle
      list(1) = c; mark(c) = .true.; n0 = 0; n = 1
      do il = 1, max_layers
        np = n
        call add_layer(list, n0, n, mark, xc(:, c))
        if (n == np) exit
      end do
      do j = 1, mesh%elem(c)%n_faces
        if (mesh%face(mesh%elem(c)%face(j))%right_neigh <= 0) cycle
        sel(1) = c; ns = 1
        do k = 2, n
          if (.not. in_cone(mesh, c, mesh%elem(c)%face(j), xc(:, list(k)))) cycle
          if (ns >= n_max) then
            if (.not. same_distance(c, sel(ns), list(k)) .or. ns == size(sel)) exit
          end if
          ns = ns + 1; sel(ns) = list(k)
        end do
        if (ns < min(ndof + 2, n_max)) cycle   ! sector cut by the boundary
        call push_stencil(sectors, c, xc(:, c), sel, ns)
        if (.not. full_rank) sectors%n = sectors%n - 1   ! degenerate : dropped
      end do
      mark(list(1:n)) = .false.
    end do
    sec_ptr(mesh%n_elems + 1) = sectors%n + 1
    call shrink(sectors)
  end subroutine build_sectors

  ! indicator of Dumbser et al. 2017, eq. (14)-(15) : sum_{1 <= |b| <= r} int_{T_E} (D_xi^b P)^2 dxi, x = x_1 + J xi
  subroutine build_ref_tet_oi(mesh)
    implicit none
    type(mesh_type), intent(in) :: mesh
    integer(kind=ENTIER) :: c, i, j, k, q, a, b, d, l, v(4), f, g
    real(kind=DOUBLE), allocatable :: pts(:, :), wts(:)
    real(kind=DOUBLE) :: jac(3, 3), m(0:nk), mass(0:nk, 0:nk), der(0:nk, nk, 0:nk)

    allocate(sig(nk, nk, mesh%n_elems)); sig = 0.0_DOUBLE
    do c = 1, mesh%n_elems
      if (mesh%elem(c)%n_faces /= ndim + 1) error stop "oi_ref_tet : simplices only"
      f = mesh%elem(c)%face(1); g = mesh%elem(c)%face(2)
      v(1:ndim) = mesh%face(f)%vert(1:ndim)
      do k = 1, ndim
        if (all(v(1:ndim) /= mesh%face(g)%vert(k))) v(ndim + 1) = mesh%face(g)%vert(k)
      end do
      jac = 0.0_DOUBLE
      do d = 1, ndim
        jac(:, d) = (mesh%vert(v(d + 1))%coord - mesh%vert(v(1))%coord)/h_ref
      end do
      call cell_points(mesh, c, degree + 1, pts, wts)
      mass = 0.0_DOUBLE
      do q = 1, size(wts)
        call monomials((pts(:, q) - xc(:, c))/h_ref, nk, m)
        do i = 0, nk
          mass(:, i) = mass(:, i) + wts(q)*m(i)*m
        end do
      end do
      mass = mass/(merge(2.0_DOUBLE, 6.0_DOUBLE, ndim == 2)*sum(wts))
      der = 0.0_DOUBLE           ! der(:, a, b) : coefficients of D_xi^b y^a
      do a = 1, nk
        der(a, a, 0) = 1.0_DOUBLE
      end do
      do b = 1, nk
        d = mul_d(b)
        do a = 1, nk
          do l = 1, nk
            if (der(l, a, mul_i(b)) == 0.0_DOUBLE) cycle
            do k = 1, ndim       ! d/dxi_d = sum_k J(k, d) d/dy_k
              if (ex(k, l) == 0) cycle
              do j = 0, l - 1
                if (ideg(j) == ideg(l) - 1 .and. ex(k, j) == ex(k, l) - 1 &
                  .and. sum(abs(ex(:, j) - ex(:, l))) == 1) exit
              end do
              der(j, a, b) = der(j, a, b) + jac(k, d)*ex(k, l)*der(l, a, mul_i(b))
            end do
          end do
        end do
        sig(:, :, c) = sig(:, :, c) + matmul(transpose(der(:, :, b)), matmul(mass, der(:, :, b)))
      end do
    end do
  end subroutine build_ref_tet_oi

  function in_cone(mesh, c, f, x) result(ok)
    implicit none
    type(mesh_type), intent(in) :: mesh
    integer(kind=ENTIER), intent(in) :: c, f
    real(kind=DOUBLE), intent(in) :: x(3)
    logical :: ok
    integer(kind=ENTIER) :: k, kp
    real(kind=DOUBLE) :: a(3), b(3), n(3), d(3), side

    ok = .true.; d = x - xc(:, c)
    if (ndim == 2) then
      a = mesh%vert(mesh%face(f)%vert(1))%coord - xc(:, c)
      b = mesh%vert(mesh%face(f)%vert(2))%coord - xc(:, c)
      side = sign(1.0_DOUBLE, a(1)*b(2) - a(2)*b(1))
      if (side*(a(1)*d(2) - a(2)*d(1)) < -1e-12_DOUBLE*norm2(a)*norm2(d)) ok = .false.
      if (side*(d(1)*b(2) - d(2)*b(1)) < -1e-12_DOUBLE*norm2(b)*norm2(d)) ok = .false.
      return
    end if
    do k = 1, mesh%face(f)%n_vert
      kp = 1 + mod(k, mesh%face(f)%n_vert)
      a = mesh%vert(mesh%face(f)%vert(k))%coord - xc(:, c)
      b = mesh%vert(mesh%face(f)%vert(kp))%coord - xc(:, c)
      n = (/a(2)*b(3) - a(3)*b(2), a(3)*b(1) - a(1)*b(3), a(1)*b(2) - a(2)*b(1)/)
      side = dot_product(n, mesh%face(f)%coord - xc(:, c))
      if (dot_product(n, d)*side < -1e-12_DOUBLE*abs(side)*norm2(n)*norm2(d)) ok = .false.
    end do
    if (dot_product(d, mesh%face(f)%coord - xc(:, c)) <= 0.0_DOUBLE) ok = .false.
  end function in_cone

  ! stencil of cell c : n_layers face layers ; served cells : c and the last layer
  subroutine build_crown(mesh)
    implicit none
    type(mesh_type), intent(in) :: mesh
    integer(kind=ENTIER) :: c, n0, n, np, il, k, try, nmin
    integer(kind=ENTIER), allocatable :: list(:), served(:)
    logical, allocatable :: mark(:)

    shared%deg = degree; shared%nk = nk
    call build_blocks(mesh)
    allocate(list(256), mark(mesh%n_elems)); mark = .false.
    do c = 1, mesh%n_elems
      list(1) = c; mark(c) = .true.; n0 = 0; n = 1; il = 0
      nmin = n_stencil_min
      do try = 1, 3   ! a degenerate stencil gets one more layer, twice at most (extruded meshes stay degenerate)
        do while (il < n_layers .or. n < nmin)
          np = n; k = n0
          call add_layer(list, n0, n, mark, xc(:, c))
          if (n == np) then   ! whole mesh taken
            n0 = k; exit
          end if
          il = il + 1
        end do
        ! ghost centre : polynomial received from its owner, only the served cells are needed
        if (mesh%elem(c)%is_ghost) then
          call new_stencil(shared, c, xc(:, c))
          exit
        end if
        call push_stencil(shared, c, xc(:, c), list, n)
        if (full_rank .or. try == 3) exit
        shared%n = shared%n - 1; nmin = n + 1
      end do
      served = [c, list(n0 + 1:n)]
      call push_served(shared, mesh, served)
      mark(list(1:n)) = .false.
    end do
    call shrink(shared)
    shared%served = shared%served(1:shared%rptr(shared%n + 1) - 1)
  end subroutine build_crown

  ! stencil of a vertex : the cells touching it (plus face layers if too few) ; served cells : those touching it
  subroutine build_node(mesh)
    implicit none
    type(mesh_type), intent(in) :: mesh
    integer(kind=ENTIER) :: v, n0, n, np, nt, k, try, nmin, n1
    integer(kind=ENTIER), allocatable :: list(:), served(:)
    logical, allocatable :: mark(:)
    logical :: owned

    shared%deg = degree; shared%nk = nk; ring%deg = 1; ring%nk = ndim
    call build_blocks(mesh)
    allocate(list(256), mark(mesh%n_elems)); mark = .false.
    do v = 1, mesh%n_vert
      nt = mesh%vert(v)%n_elems_neigh
      if (nt > size(list)) then
        deallocate(list); allocate(list(2*nt))
      end if
      list(1:nt) = mesh%vert(v)%elem_neigh(1:nt)
      owned = .false.
      do k = 1, nt
        if (.not. mesh%elem(list(k))%is_ghost) owned = .true.
      end do
      if (.not. owned) cycle
      served = list(1:nt)
      mark(list(1:nt)) = .true.; n0 = 0; n = nt
      nmin = n_stencil_min
      do try = 1, 3
        ! P2 and above : never the ring of the vertex alone. Its centroids lie close to a sphere, where |x|^2 is nearly
        ! constant : the quadratic part is ill determined and the scheme falls to order 2.4 (tetrahedra, P2)
        do while (n < nmin .or. (n0 == 0 .and. degree >= 2))
          np = n
          call add_layer(list, n0, n, mark, mesh%vert(v)%coord)
          if (n == np) exit
        end do
        call push_stencil(shared, 0, mesh%vert(v)%coord, list, n)
        if (full_rank .or. try == 3) exit
        shared%n = shared%n - 1; nmin = n + 1
      end do
      if (node_p1) then   ! smallest number of layers with a well-posed P1
        n1 = nt
        do
          if (n1 >= ndim + 2 .or. n1 == n) then
            call push_stencil(ring, 0, mesh%vert(v)%coord, list, n1)
            if (full_rank .or. n1 == n) exit
            ring%n = ring%n - 1
          end if
          n1 = n1 + 1     ! boundary vertices : next cells of the stencil, sorted by distance in each layer
        end do
      end if
      call push_served(shared, mesh, served)
      mark(list(1:n)) = .false.
    end do
    call shrink(shared)
    if (node_p1) call shrink(ring)
    shared%served = shared%served(1:shared%rptr(shared%n + 1) - 1)
  end subroutine build_node

  ! groups of cells sharing an expansion point : round-off of the change of centre ~ 1e-16 (radius/h)^degree
  subroutine build_blocks(mesh)
    implicit none
    type(mesh_type), intent(in) :: mesh
    integer(kind=ENTIER) :: c, k, n0, n, m, il, nb, i, e
    integer(kind=ENTIER), allocatable :: list(:)
    integer(kind=ENTIER), parameter :: LAYERS(6) = (/1000, 200, 40, 16, 10, 7/)

    allocate(block_of(mesh%n_elems), list(mesh%n_elems)); block_of = 0; nb = 0
    if (allocated(x_block)) deallocate(x_block)
    allocate(x_block(3, 64))
    do c = 1, mesh%n_elems
      if (block_of(c) > 0) cycle
      nb = nb + 1
      if (nb > size(x_block, 2)) call grow_r2(x_block)
      x_block(:, nb) = xc(:, c); block_of(c) = nb
      list(1) = c; n0 = 0; n = 1
      do il = 1, LAYERS(degree)
        m = n
        do i = n0 + 1, n
          do k = fptr(list(i)), fptr(list(i) + 1) - 1
            e = fneigh(k)
            if (block_of(e) > 0) cycle
            block_of(e) = nb; m = m + 1; list(m) = e
          end do
        end do
        if (m == n) exit
        n0 = n; n = m
      end do
    end do
  end subroutine build_blocks

  ! len : side of the cube with the inertia of the served cells around x0
  subroutine push_served(st, mesh, r)
    implicit none
    type(stencil_set), intent(inout) :: st
    type(mesh_type), intent(in) :: mesh
    integer(kind=ENTIER), intent(in) :: r(:)
    integer(kind=ENTIER) :: k, p, j, p0

    if (.not. allocated(st%rptr)) then
      allocate(st%rptr(1024), st%served(16384)); st%rptr(1) = 1
    end if
    if (st%n + 1 > size(st%rptr)) call grow_i(st%rptr)
    p0 = st%rptr(st%n); p = p0
    do k = 1, size(r)
      st%len(st%n) = st%len(st%n) + (12.0_DOUBLE/ndim*sum((xc(:, r(k)) - st%x0(:, st%n))**2) + lc(r(k))**2)/size(r)
      if (mesh%elem(r(k))%is_ghost) cycle
      if (p > size(st%served)) call grow_i(st%served)
      j = p
      do while (j > p0)
        if (block_of(st%served(j - 1)) <= block_of(r(k))) exit
        st%served(j) = st%served(j - 1); j = j - 1
      end do
      st%served(j) = r(k); p = p + 1
    end do
    st%len(st%n) = sqrt(st%len(st%n))
    st%rptr(st%n + 1) = p
  end subroutine push_served

  ! coefficients of stencil s
  pure subroutine apply_stencil(st, s, m, n_elems, sol, p)
    implicit none
    type(stencil_set), intent(in) :: st
    integer(kind=ENTIER), intent(in) :: s, m, n_elems
    real(kind=DOUBLE), intent(in) :: sol(5, n_elems)
    real(kind=DOUBLE), intent(out) :: p(m, 5)
    integer(kind=ENTIER) :: k, v
    real(kind=DOUBLE) :: u

    p = 0.0_DOUBLE
    do k = st%ptr(s), st%ptr(s + 1) - 1
      do v = 1, 5
        u = sol(v, st%cells(k))
        p(1:m, v) = p(1:m, v) + st%pinv(1:m, k)*u
      end do
    end do
  end subroutine apply_stencil

  ! OI = sum_{|b| >= 1} L^{2|b|} < (D^b P)^2 > over the cube of side L centred at the expansion point
  pure function OI(p, len)
    implicit none
    real(kind=DOUBLE), intent(in) :: p(nk), len
    real(kind=DOUBLE) :: OI, q(nk), s(degree)
    integer(kind=ENTIER) :: k
    s(1) = len/h_ref
    do k = 2, degree
      s(k) = s(k - 1)*s(1)
    end do
    do k = 1, nk
      q(k) = p(k)*s(ideg(k))
    end do
    OI = 0.0_DOUBLE
    do k = 1, n_osc
      OI = OI + oc(k)*q(oa(k))*q(ob(k))
    end do
  end function OI

  ! eps of the weights for the five variables, u = conservative state, len = length used in the indicator.
  ! scales : rho, sqrt(2 rho rho E) >= |rho u|, rho E ; none can vanish, and eps + OI is homogeneous in the units
  pure function weno_eps(u, len) result(e)
    implicit none
    real(kind=DOUBLE), intent(in) :: u(5), len
    real(kind=DOUBLE) :: e(5)
    if (eps_local) then
      e = (/u(1)**2, spread(2.0_DOUBLE*u(1)*u(5), 1, 3), u(5)**2/)*(len/l_dom)**2
    else
      e = eps_weno
    end if
  end function weno_eps

  ! coefficients at x0 + d from those at x0, for the five variables
  pure subroutine change_centre(p, d, q)
    implicit none
    real(kind=DOUBLE), intent(in) :: p(nk, 5), d(3)
    real(kind=DOUBLE), intent(out) :: q(nk, 5)
    real(kind=DOUBLE) :: m(0:nk), pt(5, nk), qt(5, nk), w
    integer(kind=ENTIER) :: k
    call monomials(d/h_ref, nk, m)
    pt = transpose(p); qt = pt
    do k = 1, n_pair
      w = pc(k)*m(pd(k))
      qt(:, pb(k)) = qt(:, pb(k)) + w*pt(:, pa(k))
    end do
    q = transpose(qt)
  end subroutine change_centre

  subroutine reconstruct(mesh, sol, poly, mpi_send_recv, num_procs)
    implicit none
    type(mesh_type), intent(in) :: mesh
    real(kind=DOUBLE), intent(in) :: sol(5, mesh%n_elems)
    real(kind=DOUBLE), intent(out) :: poly(nk, 5, mesh%n_elems)
    type(mpi_send_recv_type), intent(inout) :: mpi_send_recv
    integer(kind=ENTIER), intent(in) :: num_procs

    select case (recon_id)
    case (RECON_LINEAR, RECON_CWENO, RECON_CWENOZ, RECON_WENO)
      call reconstruct_by_cell(mesh%n_elems, sol, poly)
    case (RECON_CROWN, RECON_NODE)
      call reconstruct_by_stencil(mesh%n_elems, sol, poly, mpi_send_recv, num_procs)
    end select
    if (num_procs > 1) call mpi_memory_exchange(sr_face, mesh%n_elems, 5*nk, poly)
  end subroutine reconstruct

  ! classical loop : for each cell, all its stencils
  subroutine reconstruct_by_cell(n_elems, sol, poly)
    implicit none
    integer(kind=ENTIER), intent(in) :: n_elems
    real(kind=DOUBLE), intent(in) :: sol(5, n_elems)
    real(kind=DOUBLE), intent(out) :: poly(nk, 5, n_elems)
    integer(kind=ENTIER) :: c, s, k, ns, v, m
    integer(kind=ENTIER), parameter :: MAX_SEC = 32
    real(kind=DOUBLE) :: p(nk, 5, 0:MAX_SEC), si(0:MAX_SEC), w(0:MAX_SEC), lam1, lams, tau, e(5)

    m = sectors%nk
    do c = 1, n_elems
      if (central%ptr(c) == central%ptr(c + 1)) then
        poly(:, :, c) = 0.0_DOUBLE
        cycle
      end if
      call apply_stencil(central, c, nk, n_elems, sol, p(:, :, 0))
      if (recon_id == RECON_LINEAR) then
        poly(:, :, c) = p(:, :, 0)
        cycle
      end if
      ns = sec_ptr(c + 1) - sec_ptr(c)
      do k = 1, ns
        s = sec_ptr(c) + k - 1
        if (m == nk) then
          call apply_stencil(sectors, s, m, n_elems, sol, p(:, :, k))
        else
          p(:, :, k) = 0.0_DOUBLE
          call apply_stencil(sectors, s, m, n_elems, sol, p(1:m, :, k))
        end if
      end do
      if (recon_id /= RECON_WENO .and. ns > 0) then
        lam1 = 1.0_DOUBLE - 1.0_DOUBLE/lambda_center; lams = (1.0_DOUBLE - lam1)/ns
        do k = 1, ns
          p(1:m, :, 0) = p(1:m, :, 0) - lams*p(1:m, :, k)
        end do
        p(:, :, 0) = p(:, :, 0)/lam1
      else
        lam1 = lambda_center; lams = 1.0_DOUBLE
      end if
      e = weno_eps(sol(:, c), lc(c))
      do v = 1, 5
        if (oi_ref_tet .and. m == ndim) then
          si(0) = dot_product(p(:, v, 0), matmul(sig(:, :, c), p(:, v, 0)))
        else
          si(0) = OI(p(:, v, 0), lc(c))
        end if
        do k = 1, ns
          if (oi_ref_tet .and. m == ndim) then
            si(k) = dot_product(p(1:m, v, k), matmul(sig(1:m, 1:m, c), p(1:m, v, k)))
          else if (m == ndim) then
            si(k) = sum(p(1:m, v, k)**2)*(lc(c)/h_ref)**2
          else
            si(k) = OI(p(:, v, k), lc(c))
          end if
        end do
        if (recon_id == RECON_CWENOZ) then
          tau = (sum(abs(si(1:ns) - si(0)))/max(ns, 1))**b_weno
          w(0:ns) = 1.0_DOUBLE + tau/(e(v) + si(0:ns))
        else
          w(0:ns) = 1.0_DOUBLE/(e(v) + si(0:ns))**b_weno
        end if
        w(0) = lam1*w(0); w(1:ns) = lams*w(1:ns)
        w(0:ns) = w(0:ns)/sum(w(0:ns))
        if (allocated(omega0)) omega0(v, c) = w(0)
        poly(:, v, c) = w(0)*p(:, v, 0)
        do k = 1, ns
          poly(1:m, v, c) = poly(1:m, v, c) + w(k)*p(1:m, v, k)
        end do
      end do
    end do
  end subroutine reconstruct_by_cell

  ! loop on the stencils : one least squares and one weight per stencil, added to all the cells it serves.
  ! The change of centre is linear, so the sum over the stencils is made on coefficients at the expansion point
  ! of the block of the cell : one change per (stencil, block) and per cell instead of one per (stencil, cell),
  ! and a candidate costs a cell only the addition of nk + 1 numbers per variable.
  subroutine reconstruct_by_stencil(n_elems, sol, poly, mpi_send_recv, num_procs)
    implicit none
    integer(kind=ENTIER), intent(in) :: n_elems, num_procs
    real(kind=DOUBLE), intent(in) :: sol(5, n_elems)
    real(kind=DOUBLE), intent(out) :: poly(nk, 5, n_elems)
    type(mpi_send_recv_type), intent(inout) :: mpi_send_recv
    integer(kind=ENTIER) :: s, k, c, v, cs, ib
    real(kind=DOUBLE) :: p(nk, 5), q(nk, 5), a(nk + 1, 5), b(5), w, e(5), u(5), pl(ndim, 5), bl
    logical :: exchanged

    exchanged = num_procs > 1 .and. recon_id == RECON_CROWN
    if (.not. allocated(acc)) allocate(acc(nk + 1, 5, n_elems))
    acc = 0.0_DOUBLE

    if (exchanged) then  ! stencils centred on ghost cells come from their owner
      if (.not. allocated(spoly)) allocate(spoly(5*nk, n_elems))
      spoly = 0.0_DOUBLE
      do s = 1, shared%n
        if (shared%ptr(s) == shared%ptr(s + 1)) cycle   ! ghost centre
        call apply_stencil(shared, s, nk, n_elems, sol, spoly(:, s))
      end do
      call mpi_memory_exchange(sr_crown, n_elems, 5*nk, spoly)
    end if

    do s = 1, shared%n
      if (shared%rptr(s) == shared%rptr(s + 1)) cycle
      if (exchanged) then
        p = reshape(spoly(:, s), (/nk, 5/))
      else
        call apply_stencil(shared, s, nk, n_elems, sol, p)
      end if
      cs = shared%center(s); ib = 0
      if (.not. oi_per_cell) then
        if (cs > 0) then         ! crown : state of the central cell, known by all the ranks
          u = sol(:, cs)
        else                     ! node : mean of the stencil (complete on all the ranks, unlike the list of served cells)
          u = sum(sol(:, shared%cells(shared%ptr(s):shared%ptr(s + 1) - 1)), 2)/(shared%ptr(s + 1) - shared%ptr(s))
        end if
        e = weno_eps(u, shared%len(s))
        if (node_p1) then   ! p = lam1 Q + (1 - lam1) L : p is recovered when the indicators are equal
          w = 1.0_DOUBLE/lambda_center
          call apply_stencil(ring, s, ndim, n_elems, sol, pl)
          p(1:ndim, :) = p(1:ndim, :) - w*pl; p = p/(1.0_DOUBLE - w)
        end if
        do v = 1, 5
          b(v) = 1.0_DOUBLE/(e(v) + OI(p(:, v), shared%len(s)))**b_weno
        end do
        if (node_p1) then
          do v = 1, 5
            bl = w/(e(v) + sum(pl(:, v)**2)*(shared%len(s)/h_ref)**2)**b_weno
            b(v) = (1.0_DOUBLE - w)*b(v)
            p(:, v) = b(v)*p(:, v); p(1:ndim, v) = p(1:ndim, v) + bl*pl(:, v)
            b(v) = b(v) + bl; p(:, v) = p(:, v)/b(v)
          end do
        end if
      end if
      do k = shared%rptr(s), shared%rptr(s + 1) - 1
        c = shared%served(k)
        if (block_of(c) /= ib) then
          ib = block_of(c)
          call change_centre(p, x_block(:, ib) - shared%x0(:, s), a(1:nk, :))
          a(nk + 1, :) = 1.0_DOUBLE
          if (.not. oi_per_cell) then
            do v = 1, 5
              a(:, v) = b(v)*a(:, v)
            end do
          end if
        end if
        if (oi_per_cell) then
          call change_centre(p, xc(:, c) - shared%x0(:, s), q)
          e = weno_eps(sol(:, c), lc(c))
          do v = 1, 5
            w = 1.0_DOUBLE/(e(v) + OI(q(:, v), lc(c)))**b_weno
            if (c == cs) w = lambda_center*w
            acc(:, v, c) = acc(:, v, c) + w*a(:, v)
          end do
        else if (c == cs) then
          acc(:, :, c) = acc(:, :, c) + lambda_center*a
        else
          acc(:, :, c) = acc(:, :, c) + a
        end if
      end do
    end do

    do c = 1, n_elems
      if (acc(nk + 1, 1, c) <= 0.0_DOUBLE) then   ! ghost cell
        poly(:, :, c) = 0.0_DOUBLE
        cycle
      end if
      do v = 1, 5
        p(:, v) = acc(1:nk, v, c)/acc(nk + 1, v, c)
      end do
      call change_centre(p, xc(:, c) - x_block(:, block_of(c)), poly(:, :, c))
    end do
  end subroutine reconstruct_by_stencil
end module fastweno_recon_module
