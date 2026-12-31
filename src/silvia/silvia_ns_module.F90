! subfvnssilvia: Navier-Stokes solver of subfvns with the order 2 / 3 reconstruction of silvia.
! Riemann solvers, boundary states, diffusion and time step are the ns routines, unmodified.
! High order: one point per sub-face, the points of a face forming its 2x2 (3 on a triangle) Gauss rule.
module silvia_ns_module
  use precision_module
  use mesh_module
  use mpi_module
  use silvia_base_module, only: sil_order => order, sil_boundary_2d => boundary_2d, &
    sil_quad => subface_quadrature_id, SUBFACE_QUAD_GAUSS2, sil_subface_quad => subface_quad, &
    compute_cell_moments, compute_face_qpw, reconstruction, reconstruct
  use silvia_base_module, only: smooth_positivity, oi_per_variable, theta_floor, n_theta, theta_min, deriv_method, bound_relax, &
    bound_smooth, mr_weno, mr_gamma, mr_eps, der_relax, relax_slot, &
    deriv_bclose, deriv_ub, wall_cells_o1, hess_cut, bound_exempt, diag_theta, cell_moment, mr_sig
  use silvia_derivatives_module, only: der_eps, der_power, der_beta, der_central, der_common, der_m6, der_bound0
  use arbitrary_high_order_module, only: aho_gg_boundary_ls => gg_boundary_ls, eps_weight_h, weno_power, &
    hess_oi_from_grad, oi_cell_variation
  implicit none
  private
  public :: ns_silvia_init, compute_euler_flux_ho, n_theta, theta_min, relax_slot
  integer, public :: ho_order = 0
  ! nodal velocity and nodal energy scheme of silvia (its 'multi_point'), at every order ; overrides scheme
  logical, public :: multi_point_ener_on = .false.
  ! local CFL number of the point-implicit step (1: subfvns) ; same steady state
  real(kind=DOUBLE), public :: cfl_local = 1.0_DOUBLE
  ! pseudo-time step at order >= 2: 'midpoint' (subfvns), 'single', or 'ssp2' = (U + G(G(U)))/2,
  ! each step being limited from its own state (the midpoint one is not: it fails at strong shocks)
  character(len=16), public :: pseudo_time = "midpoint"
  ! variation of the nodal velocity / energy from the vertex to the Gauss point:
  ! 'node' = nodal derivatives (silvia) ; 'cell' = mean variation of the two cell polynomials, which
  ! follows the face (on a curved wall layer the nodal gradient sees the chord sagitta >> cell height)
  character(len=8), public :: nodal_extrap = "cell"
  ! prints the cell with the most negative tentative update
  logical, public :: diag_omega = .false.
  ! writes recon_diag_<rank>.dat at the next flux evaluation (theta, o2/o3 excursions per cell)
  logical, public :: diag_dump = .false.
  ! last diag_window iterations: per-cell residual, limiter and flux_limiting activity (resmap_<rank>.dat)
  integer, public :: diag_window = 0

  ! Gauss point of each sub-face, qpw of the faces (positivity check of the reconstruction)
  real(kind=DOUBLE), allocatable :: xq_sf(:, :), qpw_face(:, :, :)

contains

  ! Reads &SILVIA_PARAM (same input file) and prepares the geometry
  subroutine ns_silvia_init(mesh, filename, me)
    use ns_global_data_module, only: second_order, boundary_2d
    type(mesh_type), intent(in) :: mesh
    character(len=*), intent(in) :: filename
    integer, intent(in) :: me
    integer(kind=ENTIER) :: isf, f, k, iq
    integer :: fn, order
    logical :: gg_boundary_ls
    character(len=64) :: scheme_silvia
    namelist /SILVIA_PARAM/ order, gg_boundary_ls, scheme_silvia, cfl_local, &
      pseudo_time, diag_omega, nodal_extrap, &
      eps_weight_h, weno_power, hess_oi_from_grad, oi_cell_variation, smooth_positivity, theta_floor, oi_per_variable, &
      deriv_method, der_eps, der_power, der_beta, der_central, der_common, der_m6, der_bound0, &
      bound_relax, bound_smooth, wall_cells_o1, hess_cut, mr_weno, mr_gamma, mr_eps, der_relax, diag_window

    order = merge(2, 1, second_order)
    gg_boundary_ls = .false.
    scheme_silvia = ''
    open(newunit=fn, file=filename, status="old")
    read(fn, nml=SILVIA_PARAM)
    close(fn)
    if (order < 1 .or. order > 3) error stop "SILVIA_PARAM: order must be 1, 2 or 3"
    if (pseudo_time /= 'midpoint' .and. pseudo_time /= 'single' .and. pseudo_time /= 'ssp2') &
      error stop "SILVIA_PARAM: pseudo_time must be 'midpoint', 'single' or 'ssp2'"
    if (deriv_method /= 'aho' .and. deriv_method /= 'gg2' .and. deriv_method /= 'cweno') &
      error stop "SILVIA_PARAM: deriv_method must be 'aho', 'gg2' or 'cweno'"
    if (nodal_extrap /= 'cell' .and. nodal_extrap /= 'node') error stop "SILVIA_PARAM: nodal_extrap must be 'cell' or 'node'"
    if (deriv_method == 'cweno' .and. order /= 3) error stop "SILVIA_PARAM: deriv_method='cweno' needs order=3"
    ho_order = order
    if (scheme_silvia /= '' .and. scheme_silvia /= 'multi_point_ener') &
      error stop "SILVIA_PARAM: scheme_silvia must be '' or 'multi_point_ener'"
    multi_point_ener_on = scheme_silvia == 'multi_point_ener'
    if (me == 0 .and. multi_point_ener_on) print *, "SUBFVNSSILVIA Euler flux: multi_point_ener"
    second_order = order >= 2   ! drives the two-stage pseudo-time step, as in subfvns
    if (me == 0) print *, "SUBFVNSSILVIA order ", order, " gg_boundary_ls ", gg_boundary_ls
    if (me == 0 .and. order >= 2) print *, "SUBFVNSSILVIA derivatives ", trim(deriv_method), " ", trim(der_beta), der_eps, der_power, &
      " central ", der_central, " common ", der_common, " bound_relax ", bound_relax, " bound_smooth ", bound_smooth
    if (me == 0 .and. order >= 2) print *, "SUBFVNSSILVIA m6 weights ", der_m6, " bound0 ", der_bound0, " hess_cut ", hess_cut, &
      " mr_weno ", mr_weno, mr_gamma, mr_eps, " der_relax ", der_relax
    if (der_m6 .and. der_central) error stop "SILVIA_PARAM: der_m6 has its own central candidate"
    if (bound_relax >= 0.0_DOUBLE .and. .not. smooth_positivity) error stop "SILVIA_PARAM: bound_relax needs smooth_positivity"
    if (order == 1) return

    sil_order = order; sil_boundary_2d = boundary_2d
    sil_quad = SUBFACE_QUAD_GAUSS2; sil_subface_quad = .false.
    aho_gg_boundary_ls = gg_boundary_ls
    if (order >= 3) call compute_cell_moments(mesh)

    allocate(qpw_face(4, 9, mesh%n_faces), xq_sf(3, mesh%n_sub_faces))
    call compute_face_qpw(mesh, qpw_face)
    do isf = 1, mesh%n_sub_faces
      f = mesh%sub_face(isf)%mesh_face
      if (mesh%face(f)%n_vert /= 3 .and. mesh%face(f)%n_vert /= 4) &
        error stop "subfvnssilvia: only triangular and quadrilateral faces at order >= 2"
      do k = 1, mesh%face(f)%n_vert
        if (mesh%face(f)%vert(k) == mesh%sub_face(isf)%mesh_vert) exit
      end do
      iq = k   ! Gauss point next to vertex k; tensor ordering on a quadrangle
      if (mesh%face(f)%n_vert == 4) then
        select case (k)
        case (1); iq = 1
        case (2); iq = 3
        case (3); iq = 4
        case default; iq = 2
        end select
      end if
      xq_sf(:, isf) = qpw_face(1:3, iq, f)
    end do
    call check_points(mesh)
    if (bound_relax >= 0.0_DOUBLE) call wall_exemption(mesh)
  end subroutine ns_silvia_init

  ! Cells with a wall face: the relaxed bound of the reconstruction is not applied there
  subroutine wall_exemption(mesh)
    use ns_euler_recon_module, only: is_wall
    use ns_global_data_module, only: bc_euler_id, BC_EULER_ADHERENCE_WALL
    type(mesh_type), intent(in) :: mesh
    integer(kind=ENTIER) :: f, re
    allocate(bound_exempt(mesh%n_elems)); bound_exempt = .false.
    do f = 1, mesh%n_faces
      re = mesh%face(f)%right_neigh
      if (re > 0) cycle
      if (sil_boundary_2d .and. abs(mesh%face(f)%norm(3)) > 0.5_DOUBLE) cycle
      if (.not. is_wall(re)) then
        if (bc_euler_id(-re) /= BC_EULER_ADHERENCE_WALL) cycle
      end if
      bound_exempt(mesh%face(f)%left_neigh) = .true.
    end do
  end subroutine wall_exemption

  ! Each Gauss point must be closer to its own vertex than to the others of the face
  subroutine check_points(mesh)
    type(mesh_type), intent(in) :: mesh
    integer(kind=ENTIER) :: isf, f, k
    real(kind=DOUBLE), dimension(3) :: a, b
    do isf = 1, mesh%n_sub_faces
      f = mesh%sub_face(isf)%mesh_face
      a = xq_sf(:, isf) - mesh%face(f)%coord
      b = mesh%vert(mesh%sub_face(isf)%mesh_vert)%coord - mesh%face(f)%coord
      if (norm2(a - 0.55_DOUBLE*b) > 0.3_DOUBLE*norm2(b)) error stop "subfvnssilvia: Gauss point / vertex mismatch"
    end do
  end subroutine check_points

  ! High-order counterpart of ns compute_euler_flux (rhs = - sum of fluxes)
  ! ord = 1 (multi_point_ener only: other schemes use the ns routine) or ho_order
  subroutine compute_euler_flux_ho(mesh, sol, rhs, sum_lambda, vp, num_procs, mpi_send_recv, ord)
    use ns_euler_primitives_module, only: conserv_to_primit
    type(mesh_type), intent(in) :: mesh
    real(kind=DOUBLE), dimension(5, mesh%n_elems), intent(in) :: sol
    real(kind=DOUBLE), dimension(5, mesh%n_elems), intent(out) :: rhs
    real(kind=DOUBLE), dimension(mesh%n_elems), intent(out) :: sum_lambda
    real(kind=DOUBLE), dimension(3, mesh%n_vert), intent(inout) :: vp
    integer(kind=ENTIER), intent(in) :: num_procs
    type(mpi_send_recv_type), intent(inout) :: mpi_send_recv
    integer, intent(in) :: ord

    real(kind=DOUBLE), allocatable, save :: u(:, :), grad(:, :, :), grad_p(:, :, :)
    real(kind=DOUBLE), allocatable, save :: hess(:, :, :, :), hess_p(:, :, :, :)
    integer(kind=ENTIER) :: i

    if (.not. allocated(u)) allocate(u(5, mesh%n_elems), grad(5, 3, mesh%n_elems), &
      grad_p(5, 3, mesh%n_vert), hess(5, 3, 3, mesh%n_elems), hess_p(5, 3, 3, mesh%n_vert))
    grad = 0.0_DOUBLE; grad_p = 0.0_DOUBLE; hess = 0.0_DOUBLE; hess_p = 0.0_DOUBLE
    ! silvia reconstructs primitive variables at order 2, conservative ones at order 3
    u = sol
    if (ord == 2) then
      do i = 1, mesh%n_elems
        u(:, i) = conserv_to_primit(sol(:, i))
      end do
    end if
    if (ord >= 2 .and. deriv_method == 'gg2') call boundary_states(mesh, sol, ord)
    if (ord >= 2) call reconstruction(mesh, qpw_face, u, grad, hess, grad_p, hess_p, int(num_procs), mpi_send_recv)
    if (diag_dump .and. ord >= 2) call write_recon_diag(mesh, u, grad, hess)
    if (diag_dump .and. ord >= 3) call write_hess_check(mesh, u, int(num_procs), mpi_send_recv)

    rhs = 0.0_DOUBLE
    sum_lambda = 1.0e-12_DOUBLE
    do i = 1, mesh%n_vert
      call flux_around_vert(mesh, sol, u, grad, hess, grad_p, hess_p, i, rhs, sum_lambda, vp(:, i), ord)
    end do
  end subroutine compute_euler_flux_ho

  ! per cell: centroid, theta, second moments, then for rho and variable 5 the max over the vertices of
  ! |g.d|/|u_c| and |1/2 (d^T H d - H:M)|/|u_c| (after limiting)
  subroutine write_recon_diag(mesh, u, grad, hess)
    use mpi
    type(mesh_type), intent(in) :: mesh
    real(kind=DOUBLE), intent(in) :: u(:, :), grad(:, :, :), hess(:, :, :, :)
    real(kind=DOUBLE) :: d(3), ex(4), th, h2
    integer :: me, ierr, k, iv, j, a, b
    integer(kind=ENTIER) :: e
    character(len=64) :: fn
    call MPI_COMM_RANK(MPI_COMM_WORLD, me, ierr)
    write(fn, '(a, i0, a)') 'recon_diag_', me, '.dat'
    open(77, file=trim(fn), status='replace')
    do e = 1, mesh%n_elems
      if (mesh%elem(e)%is_ghost) cycle
      ex = 0.0_DOUBLE
      do k = 1, mesh%elem(e)%n_vert
        d = mesh%vert(mesh%elem(e)%vert(k))%coord - mesh%elem(e)%coord
        do j = 1, 2
          iv = merge(1, 5, j == 1)
          h2 = 0.0_DOUBLE
          if (allocated(cell_moment)) then
          do b = 1, 3
            do a = 1, 3
              h2 = h2 + 0.5_DOUBLE*hess(iv, a, b, e)*(d(a)*d(b) - cell_moment(a, b, e))
            end do
          end do
          end if
          ex(2*j - 1) = max(ex(2*j - 1), abs(dot_product(grad(iv, :, e), d))/abs(u(iv, e)))
          ex(2*j) = max(ex(2*j), abs(h2)/abs(u(iv, e)))
        end do
      end do
      th = 1.0_DOUBLE
      if (allocated(diag_theta)) th = diag_theta(e)
      if (allocated(mr_sig)) ex(4) = mr_sig(e)
      if (allocated(cell_moment)) then
        write(77, '(10es14.6)') mesh%elem(e)%coord(1:2), th, cell_moment(1, 1, e), cell_moment(1, 2, e), &
          cell_moment(2, 2, e), ex
      else
        write(77, '(10es14.6)') mesh%elem(e)%coord(1:2), th, 0.0_DOUBLE, 0.0_DOUBLE, 0.0_DOUBLE, ex
      end if
    end do
    close(77)
  end subroutine write_recon_diag

  ! diagnostic: raw gg2 derivatives (before limiting) against a quadratic least-squares fit of the
  ! vertex-neighbour cell averages (exact average moments), rho and rho E, in-plane
  subroutine write_hess_check(mesh, u, num_procs, mpi_send_recv)
    use mpi
    use silvia_derivatives_module, only: compute_derivatives
    use silvia_base_module, only: gamma
    use ns_euler_primitives_module, only: conserv_to_primit
    type(mesh_type), intent(in) :: mesh
    real(kind=DOUBLE), intent(in) :: u(:, :)
    integer, intent(in) :: num_procs
    type(mpi_send_recv_type), intent(inout) :: mpi_send_recv
    real(kind=DOUBLE), allocatable :: sc(:, :), g(:, :, :), gv(:, :, :), h(:, :, :, :), hv(:, :, :, :)
    real(kind=DOUBLE), allocatable :: a(:, :), rhs(:, :), sv(:), wk(:)
    integer(kind=ENTIER), allocatable :: st(:)
    real(kind=DOUBLE) :: wr(5), v2, d(2), hs, out(12), hl(2, 2), hg(2, 2), gl(2), res, nrm
    integer :: me, ierr, ns, k, j, n, c, info, rk, q, iv
    integer(kind=ENTIER) :: e
    character(len=64) :: fn
    allocate(sc(5, mesh%n_elems), g(5, 3, mesh%n_elems), gv(5, 3, mesh%n_vert), &
      h(5, 3, 3, mesh%n_elems), hv(5, 3, 3, mesh%n_vert))
    do e = 1, mesh%n_elems
      wr = conserv_to_primit(u(:, e)); v2 = sum(wr(2:4)**2) + gamma*wr(5)/wr(1)
      sc(1, e) = wr(1)**2; sc(2:4, e) = wr(1)**2*v2; sc(5, e) = u(5, e)**2
    end do
    call compute_derivatives(mesh, num_procs, mpi_send_recv, 5_ENTIER, u, sc, deriv_ub, g, gv, h, hv)
    call MPI_COMM_RANK(MPI_COMM_WORLD, me, ierr)
    write(fn, '(a, i0, a)') 'hess_check_', me, '.dat'
    open(78, file=trim(fn), status='replace')
    allocate(st(400), wk(2000))
    do e = 1, mesh%n_elems
      if (mesh%elem(e)%is_ghost) cycle
      ns = 0
      do k = 1, mesh%elem(e)%n_vert
        n = mesh%elem(e)%vert(k)
        do j = 1, mesh%vert(n)%n_elems_neigh
          c = mesh%vert(n)%elem_neigh(j)
          if (c == e .or. any(st(1:ns) == c)) cycle
          ns = ns + 1; st(ns) = c
        end do
      end do
      if (ns < 6) cycle
      hs = sqrt(cell_moment(1, 1, e) + cell_moment(2, 2, e))
      allocate(a(ns, 5), rhs(max(ns, 5), 2), sv(5))
      do j = 1, ns
        c = st(j); d = (mesh%elem(c)%coord(1:2) - mesh%elem(e)%coord(1:2))/hs
        a(j, :) = (/ d(1), d(2), 0.5_DOUBLE*(d(1)**2 + (cell_moment(1, 1, c) - cell_moment(1, 1, e))/hs**2), &
          d(1)*d(2) + (cell_moment(1, 2, c) - cell_moment(1, 2, e))/hs**2, &
          0.5_DOUBLE*(d(2)**2 + (cell_moment(2, 2, c) - cell_moment(2, 2, e))/hs**2) /)
        rhs(j, 1) = u(1, c) - u(1, e); rhs(j, 2) = u(5, c) - u(5, e)
      end do
      call dgelss(ns, 5, 2, a, ns, rhs, max(ns, 5), sv, 1.0e-10_DOUBLE, rk, wk, 2000, info)
      out = 0.0_DOUBLE
      do q = 1, 2
        iv = merge(1, 5, q == 1)
        gl = rhs(1:2, q)/hs
        hl = reshape((/ rhs(3, q), rhs(4, q), rhs(4, q), rhs(5, q) /), (/2, 2/))/hs**2
        hg = h(iv, 1:2, 1:2, e)
        res = 0.0_DOUBLE
        if (ns > 5) res = sqrt(sum(rhs(6:ns, q)**2)/ns)/abs(u(iv, e))
        nrm = sqrt(sum(hl**2))
        out(5*q - 4) = sqrt(sum((g(iv, 1:2, e) - gl)**2))/max(sqrt(sum(gl**2)), tiny(1.0_DOUBLE))
        out(5*q - 3) = sqrt(sum((hg - hl)**2))/max(nrm, tiny(1.0_DOUBLE))
        out(5*q - 2) = nrm*hs**2/abs(u(iv, e))
        out(5*q - 1) = sqrt(sum(hg**2))*hs**2/abs(u(iv, e))
        out(5*q) = res
      end do
      out(11) = sqrt(maxval(sv(1:5))/max(minval(sv(1:5)), tiny(1.0_DOUBLE)))
      out(12) = real(ns, DOUBLE)
      write(78, '(14es14.6)') mesh%elem(e)%coord(1:2), out
      deallocate(a, rhs, sv)
    end do
    close(78)
    call smooth_dump()
  contains
    ! rolling vertex-neighbour volume average of the raw Hessians (rho, rho E in-plane), passes 0, 1, 2, 4
    subroutine smooth_dump()
      real(kind=DOUBLE), allocatable :: hf(:, :), hn(:, :), keep(:, :, :)
      real(kind=DOUBLE) :: vs
      integer :: p, ip
      allocate(hf(6, mesh%n_elems), hn(6, mesh%n_elems), keep(6, 4, mesh%n_elems))
      do e = 1, mesh%n_elems
        hf(:, e) = (/ h(1, 1, 1, e), h(1, 1, 2, e), h(1, 2, 2, e), h(5, 1, 1, e), h(5, 1, 2, e), h(5, 2, 2, e) /)
      end do
      keep(:, 1, :) = hf; ip = 1
      do p = 1, 4
        do e = 1, mesh%n_elems
          if (mesh%elem(e)%is_ghost) cycle
          ns = 0; hn(:, e) = mesh%elem(e)%volume*hf(:, e); vs = mesh%elem(e)%volume
          do k = 1, mesh%elem(e)%n_vert
            n = mesh%elem(e)%vert(k)
            do j = 1, mesh%vert(n)%n_elems_neigh
              c = mesh%vert(n)%elem_neigh(j)
              if (c == e .or. any(st(1:ns) == c)) cycle
              ns = ns + 1; st(ns) = c
              hn(:, e) = hn(:, e) + mesh%elem(c)%volume*hf(:, c); vs = vs + mesh%elem(c)%volume
            end do
          end do
          hn(:, e) = hn(:, e)/vs
        end do
        do e = 1, mesh%n_elems
          if (.not. mesh%elem(e)%is_ghost) hf(:, e) = hn(:, e)
        end do
        if (num_procs > 1) call mpi_memory_exchange(mpi_send_recv, mesh%n_elems, 6_ENTIER, hf)
        if (p == 1 .or. p == 2 .or. p == 4) then
          ip = ip + 1; keep(:, ip, :) = hf
        end if
      end do
      write(fn, '(a, i0, a)') 'hess_smooth_', me, '.dat'
      open(79, file=trim(fn), status='replace')
      do e = 1, mesh%n_elems
        if (mesh%elem(e)%is_ghost) cycle
        write(79, '(27es14.6)') mesh%elem(e)%coord(1:2), u(1, e), keep(:, :, e)
      end do
      close(79)
    end subroutine smooth_dump
  end subroutine write_hess_check

  ! states closing the Green-Gauss contours of the gg2 derivatives on the non-wall boundaries
  subroutine boundary_states(mesh, sol, ord)
    use ns_euler_primitives_module, only: conserv_to_primit
    use ns_euler_recon_module, only: compute_right_state, is_wall
    use ns_global_data_module, only: bc_euler_id, BC_EULER_ADHERENCE_WALL
    type(mesh_type), intent(in) :: mesh
    real(kind=DOUBLE), dimension(5, mesh%n_elems), intent(in) :: sol
    integer, intent(in) :: ord
    real(kind=DOUBLE) :: ghost(5)
    integer(kind=ENTIER) :: isf, f, re
    if (.not. allocated(deriv_bclose)) then
      allocate(deriv_bclose(mesh%n_sub_faces), deriv_ub(5, mesh%n_sub_faces))
      deriv_ub = 0.0_DOUBLE
      do isf = 1, mesh%n_sub_faces
        re = mesh%face(mesh%sub_face(isf)%mesh_face)%right_neigh
        deriv_bclose(isf) = re < 0
        if (re >= 0) cycle
        deriv_bclose(isf) = .not. is_wall(re) .and. bc_euler_id(-re) /= BC_EULER_ADHERENCE_WALL &
          .and. .not. (sil_boundary_2d .and. abs(mesh%sub_face(isf)%norm(3)) > 0.5_DOUBLE)
      end do
    end if
    do isf = 1, mesh%n_sub_faces
      if (.not. deriv_bclose(isf)) cycle
      f = mesh%sub_face(isf)%mesh_face
      call compute_right_state(mesh, isf, mesh%face(f)%right_neigh, sol(:, mesh%face(f)%left_neigh), ghost)
      deriv_ub(:, isf) = ghost
      if (ord == 2) deriv_ub(:, isf) = conserv_to_primit(ghost)
    end do
  end subroutine boundary_states

  subroutine flux_around_vert(mesh, sol, u, grad, hess, grad_p, hess_p, iv, rhs, sum_lambda, v_vert, ord)
    use ns_global_data_module, only: scheme_id, exclude_bound_vert, SCHEME_MULTI_POINT, &
      SCHEME_MULTI_POINT_ISO, SCHEME_THREE_WAVE, SCHEME_TWO_WAVE, SCHEME_MODIFIED_THREE_WAVE
    use ns_euler_primitives_module, only: conserv_to_primit, primit_to_conserv
    use ns_euler_recon_module, only: compute_right_state, is_wall
    use ns_euler_rs_module, only: compute_lambdas_and_solve_nodal_velocity, &
      compute_lambdas_and_solve_nodal_velocity_iso, multi_point, three_wave, two_wave, modified_three_wave, &
      multi_point_ener_silvia, compute_lambdas_and_solve_nodal_ener_xq
    type(mesh_type), intent(in) :: mesh
    real(kind=DOUBLE), dimension(5, mesh%n_elems), intent(in) :: sol, u
    real(kind=DOUBLE), dimension(5, 3, mesh%n_elems), intent(in) :: grad
    real(kind=DOUBLE), allocatable, intent(in) :: hess(:, :, :, :)
    real(kind=DOUBLE), dimension(5, 3, mesh%n_vert), intent(in) :: grad_p
    real(kind=DOUBLE), dimension(5, 3, 3, mesh%n_vert), intent(in) :: hess_p
    integer(kind=ENTIER), intent(in) :: iv
    integer, intent(in) :: ord
    real(kind=DOUBLE), dimension(5, mesh%n_elems), intent(inout) :: rhs
    real(kind=DOUBLE), dimension(mesh%n_elems), intent(inout) :: sum_lambda
    real(kind=DOUBLE), dimension(3), intent(inout) :: v_vert

    integer(kind=ENTIER) :: nsf, j, isf, f, le, re, k, m
    logical :: nodal
    real(kind=DOUBLE) :: sl, sr, vn, p_bound, area, dpb, wmin
    real(kind=DOUBLE), dimension(3) :: n, dx
    real(kind=DOUBLE), dimension(5) :: ghost
    real(kind=DOUBLE), dimension(3, 3) :: gv
    real(kind=DOUBLE), dimension(3, 3, 3) :: hv
    real(kind=DOUBLE) :: ge(3), he(3, 3)
    real(kind=DOUBLE), dimension(5, 2, mesh%vert(iv)%n_sub_faces_neigh) :: w, ws
    real(kind=DOUBLE), dimension(3, mesh%vert(iv)%n_sub_faces_neigh) :: dv
    real(kind=DOUBLE), dimension(2, mesh%vert(iv)%n_sub_faces_neigh) :: lambda
    real(kind=DOUBLE), dimension(mesh%vert(iv)%n_sub_faces_neigh) :: v_bars
    real(kind=DOUBLE), dimension(5, 2) :: fl, fl3
    real(kind=DOUBLE), dimension(3, mesh%vert(iv)%n_sub_faces_neigh) :: xq
    real(kind=DOUBLE), dimension(mesh%vert(iv)%n_sub_faces_neigh) :: e_nod, de
    real(kind=DOUBLE), dimension(5) :: wp

    nsf = mesh%vert(iv)%n_sub_faces_neigh
    wmin = huge(1.0_DOUBLE)
    do j = 1, nsf
      isf = mesh%vert(iv)%sub_face_neigh(j)
      f = mesh%sub_face(isf)%mesh_face
      le = mesh%face(f)%left_neigh; re = mesh%face(f)%right_neigh
      wmin = min(wmin, mesh%sub_face(isf)%area)
      if (ord == 1) then
        xq(:, j) = mesh%vert(iv)%coord
        w(:, 1, j) = conserv_to_primit(sol(:, le))
        if (re > 0) then
          w(:, 2, j) = conserv_to_primit(sol(:, re))
        else
          call compute_right_state(mesh, isf, re, sol(:, le), ghost)
          w(:, 2, j) = conserv_to_primit(ghost)
        end if
        cycle
      end if
      xq(:, j) = xq_sf(:, isf)
      w(:, 1, j) = reconstruct(u, grad, hess, le, xq_sf(:, isf), mesh%elem(le)%coord)
      if (re > 0) then
        w(:, 2, j) = reconstruct(u, grad, hess, re, xq_sf(:, isf), mesh%elem(re)%coord)
      else
        call compute_right_state(mesh, isf, re, primit_to_conserv(w(:, 1, j)), ghost)
        w(:, 2, j) = conserv_to_primit(ghost)
      end if
    end do

    nodal = multi_point_ener_on .or. ((scheme_id == SCHEME_MULTI_POINT .or. scheme_id == SCHEME_MULTI_POINT_ISO) &
      .and. .not. (mesh%vert(iv)%is_bound .and. exclude_bound_vert))
    if (nodal) then
      ! v*(xq) = v_p + G dx + dx.H.dx/2. Removing that variation from both sides (Galilean shift,
      ! jumps unchanged) lets the ns nodal solver return v_p itself.
      call nodal_derivatives(mesh, sol, grad_p, hess_p, iv, ord, gv, hv, ge, he)
      de = 0.0_DOUBLE; dv = 0.0_DOUBLE
      if (nodal_extrap == 'cell' .and. ord >= 2) then
        do j = 1, nsf
          f = mesh%sub_face(mesh%vert(iv)%sub_face_neigh(j))%mesh_face
          le = mesh%face(f)%left_neigh; re = mesh%face(f)%right_neigh
          wp = reconstruct(u, grad, hess, le, mesh%vert(iv)%coord, mesh%elem(le)%coord)
          dv(:, j) = w(2:4, 1, j) - wp(2:4); de(j) = etot(w(:, 1, j)) - etot(wp)
          if (re > 0) then
            wp = reconstruct(u, grad, hess, re, mesh%vert(iv)%coord, mesh%elem(re)%coord)
            dv(:, j) = 0.5_DOUBLE*(dv(:, j) + w(2:4, 2, j) - wp(2:4))
            de(j) = 0.5_DOUBLE*(de(j) + etot(w(:, 2, j)) - etot(wp))
          end if
        end do
      end if
      if (nodal_extrap == 'node') then
      do j = 1, nsf
        dx = xq(:, j) - mesh%vert(iv)%coord
        dv(:, j) = matmul(gv, dx)
        do m = 1, 3
          do k = 1, 3
            dv(:, j) = dv(:, j) + 0.5_DOUBLE*hv(:, k, m)*dx(k)*dx(m)
          end do
        end do
      end do
      end if
      ws = w
      do j = 1, nsf
        ws(2:4, 1, j) = ws(2:4, 1, j) - dv(:, j)
        ws(2:4, 2, j) = ws(2:4, 2, j) - dv(:, j)
      end do
      lambda = 0.0_DOUBLE; v_bars = 0.0_DOUBLE
      if (scheme_id == SCHEME_MULTI_POINT .or. multi_point_ener_on) then
        call compute_lambdas_and_solve_nodal_velocity(mesh, iv, ws, lambda, v_bars, v_vert, p_bound)
      else
        call compute_lambdas_and_solve_nodal_velocity_iso(mesh, iv, ws, lambda, v_bars, v_vert, p_bound)
      end if
      if (multi_point_ener_on) call nodal_energy()
    else
      v_vert = 0.0_DOUBLE
    end if

    do j = 1, nsf
      isf = mesh%vert(iv)%sub_face_neigh(j)
      f = mesh%sub_face(isf)%mesh_face
      le = mesh%face(f)%left_neigh; re = mesh%face(f)%right_neigh
      n = mesh%sub_face(isf)%norm; area = mesh%sub_face(isf)%area
      if (multi_point_ener_on) then
        if (is_zface(isf)) cycle   ! as silvia: no in-plane contribution
        vn = 0.0_DOUBLE
        if (.not. is_wall(re)) vn = dot_product(v_vert + dv(:, j), n)
        call multi_point_ener_silvia(w(:, 1, j), w(:, 2, j), n, fl, vn, e_nod(j), lambda(1, j), lambda(2, j), sl, sr)
      else if (nodal) then
        vn = 0.0_DOUBLE
        if (.not. is_wall(re)) vn = dot_product(v_vert + dv(:, j), n)
        call multi_point(w(:, 1, j), w(:, 2, j), n, fl, vn, lambda(1, j), lambda(2, j), sl, sr)
        if (.not. is_wall(re)) then
          ! pressure-jump work with v_p (not v*(xq)): its sum around the node vanishes like the force
          dpb = -dot_product(fl(2:4, 1) + fl(2:4, 2), n)
          fl(5, :) = fl(5, :) + 0.5_DOUBLE*dpb*dot_product(dv(:, j), n)
        end if
        if (scheme_id == SCHEME_MULTI_POINT_ISO) then
          call three_wave(w(:, 1, j), w(:, 2, j), n, fl3, sl, sr)
          fl = (wmin/area)*fl + (1.0_DOUBLE - wmin/area)*fl3
        end if
      else
        select case (scheme_id)
        case (SCHEME_THREE_WAVE)
          call three_wave(w(:, 1, j), w(:, 2, j), n, fl, sl, sr)
        case (SCHEME_MODIFIED_THREE_WAVE)
          call modified_three_wave(w(:, 1, j), w(:, 2, j), n, fl, sl, sr)
        case (SCHEME_TWO_WAVE, SCHEME_MULTI_POINT)
          call two_wave(w(:, 1, j), w(:, 2, j), n, fl, sl, sr)
        case (SCHEME_MULTI_POINT_ISO)
          call two_wave(w(:, 1, j), w(:, 2, j), n, fl, sl, sr)
          call three_wave(w(:, 1, j), w(:, 2, j), n, fl3, sl, sr)
          fl = (wmin/area)*fl + (1.0_DOUBLE - wmin/area)*fl3
        case default
          error stop "subfvnssilvia: scheme not available at order >= 2"
        end select
      end if
      rhs(:, le) = rhs(:, le) - area*fl(:, 1)
      sum_lambda(le) = sum_lambda(le) + area*max(0.0_DOUBLE, -sl)
      if (re > 0) then
        rhs(:, re) = rhs(:, re) - area*fl(:, 2)
        sum_lambda(re) = sum_lambda(re) + area*max(0.0_DOUBLE, sr)
      end if
    end do
  contains
    logical function is_zface(id)
      use ns_global_data_module, only: boundary_2d
      integer(kind=ENTIER), intent(in) :: id
      is_zface = boundary_2d .and. abs(mesh%sub_face(id)%norm(3)) > 1.0e-6_DOUBLE
    end function is_zface

    ! Nodal total energy at each point, sub-faces normal to z left out, walls with half weight (mirror ghost)
    subroutine nodal_energy()
      integer(kind=ENTIER) :: jj, id, ng, ll, rr, a, b, loc(nsf)
      real(kind=DOUBLE) :: wt(nsf), nn(3, nsf), ll2(2, nsf), wl(5, nsf), wr(5, nsf), xx(3, nsf)
      real(kind=DOUBLE) :: en, ul(5), ur(5)
      if (ord == 2) ge = 0.0_DOUBLE
      if (nodal_extrap == 'cell') then
        call nodal_energy_cell()
        return
      end if
      ng = 0
      do jj = 1, nsf
        id = mesh%vert(iv)%sub_face_neigh(jj)
        if (is_zface(id)) cycle
        ll = mesh%face(mesh%sub_face(id)%mesh_face)%left_neigh
        rr = mesh%face(mesh%sub_face(id)%mesh_face)%right_neigh
        ng = ng + 1; loc(ng) = jj
        wt(ng) = mesh%sub_face(id)%area*merge(0.5_DOUBLE, 1.0_DOUBLE, is_wall(rr))
        nn(:, ng) = mesh%sub_face(id)%norm; xx(:, ng) = xq(:, jj)
        wl(:, ng) = w(:, 1, jj); wr(:, ng) = w(:, 2, jj); ll2(:, ng) = lambda(:, jj)
        if (ord == 2) then   ! gradient of e from the cell values
          ul = sol(:, ll)
          if (rr > 0) then
            ur = sol(:, rr)
          else
            call compute_right_state(mesh, id, rr, ul, ur)
          end if
          ge = ge + mesh%sub_face(id)%area*(ur(5)/ur(1) - ul(5)/ul(1))*nn(:, ng)/mesh%vert(iv)%volume
        end if
      end do
      call compute_lambdas_and_solve_nodal_ener_xq(ng, wt(1:ng), nn(:, 1:ng), ll2(1, 1:ng), ll2(2, 1:ng), &
        wl(:, 1:ng), wr(:, 1:ng), en, ge, he, xx(:, 1:ng), mesh%vert(iv)%coord)
      e_nod = en
      do jj = 1, ng
        dx = xx(:, jj) - mesh%vert(iv)%coord
        e_nod(loc(jj)) = en + dot_product(ge, dx)
        do b = 1, 3
          do a = 1, 3
            e_nod(loc(jj)) = e_nod(loc(jj)) + 0.5_DOUBLE*he(a, b)*dx(a)*dx(b)
          end do
        end do
      end do
    end subroutine nodal_energy

    ! Same balance (compute_lambdas_and_solve_nodal_ener_xq) with the variations de(j)
    subroutine nodal_energy_cell()
      integer(kind=ENTIER) :: jj, id
      real(kind=DOUBLE) :: a, num, den, ll, lr
      num = 0.0_DOUBLE; den = 0.0_DOUBLE
      do jj = 1, nsf
        id = mesh%vert(iv)%sub_face_neigh(jj)
        if (is_zface(id)) cycle
        ll = lambda(1, jj); lr = lambda(2, jj)
        a = mesh%sub_face(id)%area*merge(0.5_DOUBLE, 1.0_DOUBLE, &
          is_wall(mesh%face(mesh%sub_face(id)%mesh_face)%right_neigh))
        num = num + a*(ll*etot(w(:, 1, jj)) + lr*etot(w(:, 2, jj)) - w(5, 2, jj)*dot_product(w(2:4, 2, jj), mesh%sub_face(id)%norm) &
          + w(5, 1, jj)*dot_product(w(2:4, 1, jj), mesh%sub_face(id)%norm) - (ll + lr)*de(jj))
        den = den + a*(ll + lr)
      end do
      e_nod = num/den + de
    end subroutine nodal_energy_cell

    pure real(kind=DOUBLE) function etot(ww)
      use ns_global_data_module, only: gamma
      real(kind=DOUBLE), intent(in) :: ww(5)
      etot = ww(5)/((gamma - 1.0_DOUBLE)*ww(1)) + 0.5_DOUBLE*dot_product(ww(2:4), ww(2:4))
    end function etot
  end subroutine flux_around_vert

  ! Gradient and Hessian of velocity (gv, hv) and total energy (ge, he ; order 3) at a vertex
  subroutine nodal_derivatives(mesh, sol, grad_p, hess_p, iv, ord, gv, hv, ge, he)
    type(mesh_type), intent(in) :: mesh
    real(kind=DOUBLE), dimension(5, mesh%n_elems), intent(in) :: sol
    real(kind=DOUBLE), dimension(5, 3, mesh%n_vert), intent(in) :: grad_p
    real(kind=DOUBLE), dimension(5, 3, 3, mesh%n_vert), intent(in) :: hess_p
    integer(kind=ENTIER), intent(in) :: iv
    integer, intent(in) :: ord
    real(kind=DOUBLE), intent(out) :: gv(3, 3), hv(3, 3, 3), ge(3), he(3, 3)
    integer(kind=ENTIER) :: j, m, e
    real(kind=DOUBLE) :: ua(5), va(3), vol
    gv = 0.0_DOUBLE; hv = 0.0_DOUBLE; ge = 0.0_DOUBLE; he = 0.0_DOUBLE
    if (ord == 1) return
    if (ord == 2) then
      gv = grad_p(2:4, :, iv)
      return
    end if
    ua = 0.0_DOUBLE; vol = 0.0_DOUBLE
    do j = 1, mesh%vert(iv)%n_elems_neigh
      e = mesh%vert(iv)%elem_neigh(j)
      ua = ua + mesh%elem(e)%volume*sol(:, e); vol = vol + mesh%elem(e)%volume
    end do
    ua = ua/vol; va = ua(2:4)/ua(1)
    do j = 1, 3
      gv(:, j) = (grad_p(2:4, j, iv) - va*grad_p(1, j, iv))/ua(1)
      ge(j) = (grad_p(5, j, iv) - ua(5)/ua(1)*grad_p(1, j, iv))/ua(1)
    end do
    do j = 1, 3
      do m = 1, 3
        hv(:, j, m) = (hess_p(2:4, j, m, iv) - va*hess_p(1, j, m, iv) &
          - gv(:, j)*grad_p(1, m, iv) - gv(:, m)*grad_p(1, j, iv))/ua(1)
        he(j, m) = (hess_p(5, j, m, iv) - ua(5)/ua(1)*hess_p(1, j, m, iv) &
          - ge(j)*grad_p(1, m, iv) - ge(m)*grad_p(1, j, iv))/ua(1)
      end do
    end do
  end subroutine nodal_derivatives
end module silvia_ns_module
