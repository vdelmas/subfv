! subfvswe: 2D shallow water on native 2D CGNS meshes (bathymetry = node z).
! First order FV, two_wave HLL (positivity, no wet/dry threshold), Audusse
! hydrostatic reconstruction, semi-implicit Manning; BCs: wall, transmissive,
! discharge (Q, m3/s, spread over the inlet edges by length), level (eta).
! second_order: gradients of eta and (u, v) per cell from the nodal gradients
! (subfveuler method 4 combination), grad h = grad eta (lake at rest kept), SSP-RK2.
! The procedures only use their arguments (and the BC_* constants): movable to a module.
program swe_main
  use mpi
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use precision_module
  use mpi_module
  use mesh_module
  use mesh_reading_module
  use mesh_connectivity_module
  use mesh_geometry_module
  use mesh2d_geometry_module, only: mesh_is_2d, mesh2d_extract_bathy
  implicit none

  integer, parameter :: MAX_BC = 32, BC_WALL = 1, BC_TRANSMISSIVE = 2, BC_DISCHARGE = 3, BC_LEVEL = 4
  type(mesh_type) :: mesh
  type(mpi_send_recv_type) :: mpi_send_recv
  integer(kind=ENTIER) :: me, num_procs, mpi_ierr, funit, iter, i_out, n_neg, ne
  integer(kind=ENTIER), dimension(0:MAX_BC) :: bck
  real(kind=DOUBLE), dimension(:, :), allocatable :: sol, res, sol0
  real(kind=DOUBLE), dimension(:, :, :), allocatable :: grad, gnod
  real(kind=DOUBLE), dimension(:), allocatable :: z_vert, zb, slam, uc, vc, dtc
  real(kind=DOUBLE), dimension(0:MAX_BC) :: qbc, len_bc
  real(kind=DOUBLE) :: t, dt, dt_clip, t_out, vol0, t0, dt_min, u_max, h_min, t_loop, n_own
  real(kind=DOUBLE), dimension(2) :: rnorm, rmax
  character(len=255) :: msg

  character(len=255) :: meshfile_path = '', meshfile = 'mesh.cgns', init = 'riemann_x', prefix = 'swe'
  integer(kind=ENTIER) :: n_bc = 0, n_output = 1, n_iter_print = 1000, n_iter_residual = 100, fn_res
  character(len=255), dimension(MAX_BC) :: bc_name = '', bc_type = 'wall'
  real(kind=DOUBLE), dimension(MAX_BC) :: bc_val = 0.0_DOUBLE
  real(kind=DOUBLE) :: g = 9.81_DOUBLE, cfl = 0.9_DOUBLE, tmax = 1.0_DOUBLE, manning = 0.0_DOUBLE
  real(kind=DOUBLE) :: x0 = 0.0_DOUBLE, h_l = 1.0_DOUBLE, u_l = 0.0_DOUBLE, v_l = 0.0_DOUBLE
  real(kind=DOUBLE) :: h_r = 1.0_DOUBLE, u_r = 0.0_DOUBLE, v_r = 0.0_DOUBLE, eta0 = 1.0_DOUBLE
  logical :: second_order = .false.
  ! local_dt: every cell advances with its own CFL step (steady state only); t follows the smallest step
  logical :: local_dt = .false.
  ! residual.dat written every n_iter_residual steps (as subfvns); steady state: stop once the L2 norms
  ! of dh/dt and |d(hu,hv)/dt| over a full step are below steady_tol times their maximum (0 = off)
  real(kind=DOUBLE) :: steady_tol = 0.0_DOUBLE
  ! init='restart': state read from the per-rank files <rank>_<restart_file>.vtu (same mesh and rank
  ! count, checked on zb); the run resumes at t_start and appends to residual.dat
  character(len=255) :: restart_file = ''
  real(kind=DOUBLE) :: t_start = 0.0_DOUBLE
  namelist /INPUT_PARAM/ meshfile_path, meshfile, n_bc, bc_name, bc_type, bc_val, g, cfl, tmax, &
    manning, init, x0, h_l, u_l, v_l, h_r, u_r, v_r, eta0, n_output, prefix, n_iter_print, second_order, &
    steady_tol, n_iter_residual, local_dt, restart_file, t_start

  call MPI_INIT(mpi_ierr)
  call MPI_COMM_RANK(MPI_COMM_WORLD, me, mpi_ierr)
  call MPI_COMM_SIZE(MPI_COMM_WORLD, num_procs, mpi_ierr)
  t0 = MPI_WTIME()
  open (newunit=funit, file="input_data.f", status="old")
  read (funit, nml=INPUT_PARAM)
  close (funit)

  ! mesh, bathymetry from the node z, flattened 2D geometry
  call read_mesh_msh(mesh, meshfile_path, meshfile, n_bc, bc_name, me, num_procs, mpi_send_recv)
  ! sub-entities (dual areas) only needed by the second-order gradients
  call build_mesh(mesh, num_procs, mpi_send_recv, second_order, .false.)
  if (.not. mesh_is_2d(mesh)) call fatal("subfvswe needs a native 2D mesh (CGNS cell_dim = 2)")
  call mesh2d_extract_bathy(mesh, z_vert, zb)
  call compute_geometry_mesh(mesh, second_order, .false., me, num_procs)
  call setup_bc(mesh, n_bc, bc_type, len_bc, bck)

  ne = mesh%n_elems
  allocate (sol(3, ne), res(3, ne), slam(ne), uc(ne), vc(ne), sol0(3, ne), dtc(ne))
  allocate (grad(2, 3, ne), gnod(2, 3, mesh%n_vert))
  grad = 0.0_DOUBLE
  if (trim(init) == 'restart') then
    call read_restart(mesh, zb, restart_file, me, sol)
  else
    call init_sol(mesh, zb, init, x0, [h_l, u_l, v_l], [h_r, u_r, v_r], eta0, sol)
  end if
  call mpi_memory_exchange(mpi_send_recv, ne, 3_ENTIER, sol)
  vol0 = total_volume(mesh, sol)

  t_out = tmax/real(max(n_output, 1), DOUBLE)
  t = 0.0_DOUBLE
  if (trim(init) == 'restart') t = t_start
  iter = 0
  ! a restart continues the output numbering after the last output time reached
  i_out = int(t/t_out*(1.0_DOUBLE + 1e-12_DOUBLE), ENTIER)
  n_neg = 0
  dt_min = huge(1.0_DOUBLE)
  u_max = 0.0_DOUBLE
  h_min = huge(1.0_DOUBLE)
  if (trim(init) /= 'restart') call write_output(mesh, sol, zb, prefix, i_out)
  n_own = real(count(.not. mesh%elem(1:ne)%is_ghost), DOUBLE)
  call MPI_ALLREDUCE(MPI_IN_PLACE, n_own, 1, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, mpi_ierr)
  rmax = 0.0_DOUBLE
  rnorm = 0.0_DOUBLE
  call open_residual_file(me, n_bc, bc_name, bck, trim(init) == 'restart', fn_res)
  t_loop = MPI_WTIME()
  do while (t < tmax*(1.0_DOUBLE - 1e-12_DOUBLE))
    call stage_residual(mesh, mpi_send_recv, sol, zb, g, bck, bc_val, len_bc, second_order, &
      uc, vc, gnod, grad, res, slam, qbc)
    call compute_dt(mesh, slam, cfl, local_dt, dt, dtc)
    dt_min = min(dt_min, dt)
    ! clip to the next output time; local steps scale with the global one
    dt_clip = min(dt, real(i_out + 1, DOUBLE)*t_out - t)
    if (local_dt) then
      dtc = dtc*(dt_clip/dt)
    else
      dtc = dt_clip
    end if
    dt = dt_clip
    sol0 = sol
    call update(mesh, g, manning, dtc, res, sol, n_neg, u_max, h_min)
    call mpi_memory_exchange(mpi_send_recv, ne, 3_ENTIER, sol)
    if (second_order) then
      ! SSP-RK2 (Heun): second stage with the same dt, then average with the start state
      call stage_residual(mesh, mpi_send_recv, sol, zb, g, bck, bc_val, len_bc, second_order, &
        uc, vc, gnod, grad, res, slam, qbc)
      call update(mesh, g, manning, dtc, res, sol, n_neg, u_max, h_min)
      sol = 0.5_DOUBLE*(sol0 + sol)
      call mpi_memory_exchange(mpi_send_recv, ne, 3_ENTIER, sol)
    end if
    t = t + dt
    iter = iter + 1
    if (mod(iter, n_iter_print) == 0) &
      call print_status(me, iter, t, dt, n_bc, bc_name, bck, qbc, rnorm/max(rmax, tiny(1.0_DOUBLE)))
    if (mod(iter, n_iter_residual) == 0) then
      rnorm = step_norms(mesh, sol, sol0, dtc)
      rmax = max(rmax, rnorm)
      call write_residual(me, fn_res, iter, t, MPI_WTIME() - t_loop, rnorm, rmax, n_bc, bck, qbc)
      ! the residual is a global sum, so a NaN/Inf in any owned cell reaches every rank
      if (.not. all(ieee_is_finite(rnorm))) then
        call write_output(mesh, sol, zb, prefix, i_out + 1)
        write (msg, '(a,i0,a,i0)') "NaN/Inf in the solution at iteration ", iter, ": state written as output ", i_out + 1
        call fatal(trim(msg))
      end if
      if (maxval(rnorm/max(rmax, tiny(1.0_DOUBLE))) < steady_tol) then
        if (me == 0) print '(a,es10.3)', " [swe] steady state: relative residuals of h and (hu,hv) below ", steady_tol
        exit
      end if
    end if
    if (t >= real(i_out + 1, DOUBLE)*t_out*(1.0_DOUBLE - 1e-12_DOUBLE)) then
      i_out = i_out + 1
      call write_output(mesh, sol, zb, prefix, i_out)
    end if
  end do

  t_loop = MPI_WTIME() - t_loop
  ! stopped before tmax (steady state): the final state is written too
  if (t < tmax*(1.0_DOUBLE - 1e-12_DOUBLE)) call write_output(mesh, sol, zb, prefix, i_out + 1)
  call print_status(me, iter, t, dt, n_bc, bc_name, bck, qbc, rnorm/max(rmax, tiny(1.0_DOUBLE)))
  if (me == 0) close (fn_res)
  call MPI_ALLREDUCE(MPI_IN_PLACE, n_neg, 1, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, mpi_ierr)
  call MPI_ALLREDUCE(MPI_IN_PLACE, u_max, 1, MPI_DOUBLE_PRECISION, MPI_MAX, MPI_COMM_WORLD, mpi_ierr)
  call MPI_ALLREDUCE(MPI_IN_PLACE, h_min, 1, MPI_DOUBLE_PRECISION, MPI_MIN, MPI_COMM_WORLD, mpi_ierr)
  vol0 = total_volume(mesh, sol) - vol0
  call write_dat(mesh, sol, zb, prefix, me)
  if (me == 0) then
    print '(a,i0,a,es12.5,a,f9.3,a)', " [swe] ", iter, " iterations, t = ", t, ", wall ", MPI_WTIME() - t0, " s"
    print '(a,f9.3,a,f8.4,a)', " [swe] time loop ", t_loop, " s, ", &
      1e6_DOUBLE*t_loop*num_procs/(max(iter, 1)*n_own), " us per cell update and core (outputs included)"
    print '(a,es12.5)', " [swe] volume change ", vol0
    print '(a,es10.3,a,es10.3,a,es10.3,a,i0)', " [swe] min CFL dt ", dt_min, ", max |u| ", u_max, &
      ", min positive h ", h_min, ", negative depths ", n_neg
  end if
  call MPI_FINALIZE(mpi_ierr)

contains

  ! Residual of the current state; at second order the gradients come first and are
  ! exchanged (one ghost layer is not enough to compute them on ghost cells).
  subroutine stage_residual(mesh, mpi_send_recv, sol, zb, g, bck, bc_val, len_bc, second_order, &
      uc, vc, gnod, grad, res, slam, qbc)
    type(mesh_type), intent(in) :: mesh
    type(mpi_send_recv_type), intent(inout) :: mpi_send_recv
    real(kind=DOUBLE), dimension(:, :), intent(in) :: sol
    real(kind=DOUBLE), dimension(:), intent(in) :: zb, bc_val
    real(kind=DOUBLE), intent(in) :: g
    integer(kind=ENTIER), dimension(0:), intent(in) :: bck
    real(kind=DOUBLE), dimension(0:), intent(in) :: len_bc
    logical, intent(in) :: second_order
    real(kind=DOUBLE), dimension(:), intent(inout) :: uc, vc
    real(kind=DOUBLE), dimension(:, :, :), intent(inout) :: gnod, grad
    real(kind=DOUBLE), dimension(:, :), intent(out) :: res
    real(kind=DOUBLE), dimension(:), intent(out) :: slam
    real(kind=DOUBLE), dimension(0:), intent(out) :: qbc
    call cell_velocities(mesh, sol, uc, vc)
    if (second_order) then
      call compute_gradients(mesh, sol, zb, uc, vc, gnod, grad)
      call mpi_memory_exchange(mpi_send_recv, mesh%n_elems, 6_ENTIER, grad)
    end if
    call compute_residual(mesh, sol, zb, g, bck, bc_val, len_bc, uc, vc, second_order, grad, res, slam, qbc)
  end subroutine stage_residual

  subroutine fatal(msg)
    character(len=*), intent(in) :: msg
    integer :: rank, ierr
    call MPI_COMM_RANK(MPI_COMM_WORLD, rank, ierr)
    if (rank == 0) print *, achar(27)//"[31m[-] "//msg//achar(27)//"[0m"
    call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
  end subroutine fatal

  ! BC kinds from the namelist strings (Euler style), length of every BC (tag 0 = untagged).
  subroutine setup_bc(mesh, n_bc, bc_type, len_bc, bck)
    type(mesh_type), intent(in) :: mesh
    integer(kind=ENTIER), intent(in) :: n_bc
    character(len=*), dimension(:), intent(in) :: bc_type
    real(kind=DOUBLE), dimension(0:), intent(out) :: len_bc
    integer(kind=ENTIER), dimension(0:), intent(out) :: bck
    integer(kind=ENTIER) :: f, k, ierr
    len_bc = 0.0_DOUBLE
    do f = 1, mesh%n_faces
      if (mesh%face(f)%right_neigh <= 0 .and. .not. mesh%elem(mesh%face(f)%left_neigh)%is_ghost) &
        len_bc(-mesh%face(f)%right_neigh) = len_bc(-mesh%face(f)%right_neigh) + mesh%face(f)%area
    end do
    call MPI_ALLREDUCE(MPI_IN_PLACE, len_bc, size(len_bc), MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
    bck = BC_WALL
    do k = 1, n_bc
      select case (trim(bc_type(k)))
      case ('wall')
        bck(k) = BC_WALL
      case ('transmissive')
        bck(k) = BC_TRANSMISSIVE
      case ('discharge')
        bck(k) = BC_DISCHARGE
      case ('level')
        bck(k) = BC_LEVEL
      case default
        call fatal("unknown bc_type '"//trim(bc_type(k))//"'")
      end select
    end do
  end subroutine setup_bc

  ! (h, hu, hv) of the owned cells from this rank's VTU output; zb must match (same mesh and partition).
  subroutine read_restart(mesh, zb, restart_file, me, sol)
    type(mesh_type), intent(in) :: mesh
    real(kind=DOUBLE), dimension(:), intent(in) :: zb
    character(len=*), intent(in) :: restart_file
    integer(kind=ENTIER), intent(in) :: me
    real(kind=DOUBLE), dimension(:, :), intent(out) :: sol
    real(kind=DOUBLE), dimension(size(zb)) :: zr
    integer(kind=ENTIER) :: fu, ios, n_bad, ierr
    character(len=255) :: fname
    write (fname, '(i0,a,a,a)') me, "_", trim(restart_file), ".vtu"
    open (newunit=fu, file=trim(fname), status="old", action="read", iostat=ios)
    n_bad = merge(0, 1, ios == 0)
    call MPI_ALLREDUCE(MPI_IN_PLACE, n_bad, 1, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, ierr)
    if (n_bad > 0) call fatal("restart: a rank cannot open its file <rank>_"//trim(restart_file)//".vtu")
    sol = 0.0_DOUBLE
    zr = 0.0_DOUBLE
    n_bad = 0
    call read_vtu_array(mesh, fu, "h", sol(1, :), n_bad)
    call read_vtu_array(mesh, fu, "hu", sol(2, :), n_bad)
    call read_vtu_array(mesh, fu, "hv", sol(3, :), n_bad)
    call read_vtu_array(mesh, fu, "zb", zr, n_bad)
    close (fu)
    n_bad = n_bad + count(abs(zr - zb) > 1e-9_DOUBLE*(1.0_DOUBLE + abs(zb)) .and. .not. mesh%elem(1:size(zb))%is_ghost)
    call MPI_ALLREDUCE(MPI_IN_PLACE, n_bad, 1, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, ierr)
    if (n_bad > 0) call fatal("restart: "//trim(restart_file)//" does not match the mesh (other mesh or rank count?)")
  end subroutine read_restart

  ! DataArray 'name' of an open VTU, searched from the file start; values in owned-cell order.
  ! n_bad counts a missing array or unreadable values (the caller reduces it over the ranks).
  subroutine read_vtu_array(mesh, fu, name, v, n_bad)
    type(mesh_type), intent(in) :: mesh
    integer(kind=ENTIER), intent(in) :: fu
    character(len=*), intent(in) :: name
    real(kind=DOUBLE), dimension(:), intent(inout) :: v
    integer(kind=ENTIER), intent(inout) :: n_bad
    character(len=512) :: line
    integer(kind=ENTIER) :: k, ios
    rewind (fu)
    do
      read (fu, '(a)', iostat=ios) line
      if (ios /= 0) then
        n_bad = n_bad + 1
        return
      end if
      if (index(line, "Name='"//name//"'") > 0) exit
    end do
    do k = 1, size(v)
      if (mesh%elem(k)%is_ghost) cycle
      read (fu, *, iostat=ios) v(k)
      if (ios /= 0) then
        n_bad = n_bad + 1
        return
      end if
    end do
  end subroutine read_vtu_array

  ! riemann_x: (h, u, v) = wl for x < x0, wr beyond; lake_at_rest: flat level eta0.
  subroutine init_sol(mesh, zb, init, x0, wl, wr, eta0, sol)
    type(mesh_type), intent(in) :: mesh
    real(kind=DOUBLE), dimension(:), intent(in) :: zb
    character(len=*), intent(in) :: init
    real(kind=DOUBLE), intent(in) :: x0, eta0
    real(kind=DOUBLE), dimension(3), intent(in) :: wl, wr
    real(kind=DOUBLE), dimension(:, :), intent(out) :: sol
    integer(kind=ENTIER) :: k
    do k = 1, mesh%n_elems
      select case (trim(init))
      case ('riemann_x')
        if (mesh%elem(k)%coord(1) < x0) then
          sol(:, k) = wl(1)*[1.0_DOUBLE, wl(2), wl(3)]
        else
          sol(:, k) = wr(1)*[1.0_DOUBLE, wr(2), wr(3)]
        end if
      case ('lake_at_rest')
        sol(:, k) = [max(0.0_DOUBLE, eta0 - zb(k)), 0.0_DOUBLE, 0.0_DOUBLE]
      case default
        call fatal("unknown init '"//trim(init)//"'")
      end select
    end do
  end subroutine init_sol

  ! two_wave HLL (subfveuler, rho -> h, p -> g h^2/2, c = sqrt(g h)) in the face frame:
  ! lambda = max(h c, -h du), -h du keeps h* = (lambda_l + lambda_r)/(sr - sl) > 0. Euler's
  ! sqrt(rho (p_other - p)+) bound protects the internal energy, absent here: dropped (it
  ! blows up next to a near-dry face). A dry side (h = 0) takes the exact dry-front speed.
  pure subroutine two_wave(g, hl, unl, utl, hr, unr, utr, f, sl, sr)
    real(kind=DOUBLE), intent(in) :: g, hl, unl, utl, hr, unr, utr
    real(kind=DOUBLE), dimension(3), intent(out) :: f
    real(kind=DOUBLE), intent(out) :: sl, sr
    real(kind=DOUBLE) :: cl, cr, pl, pr
    f = 0.0_DOUBLE
    sl = 0.0_DOUBLE
    sr = 0.0_DOUBLE
    if (hl <= 0.0_DOUBLE .and. hr <= 0.0_DOUBLE) return
    cl = sqrt(g*hl)
    cr = sqrt(g*hr)
    pl = 0.5_DOUBLE*g*hl**2
    pr = 0.5_DOUBLE*g*hr**2
    ! lambda/h = max(c, -du)
    if (hl > 0.0_DOUBLE) then
      sl = unl - max(cl, unl - unr)
    else
      sl = unr - 2.0_DOUBLE*cr
    end if
    if (hr > 0.0_DOUBLE) then
      sr = unr + max(cr, unl - unr)
    else
      sr = unl + 2.0_DOUBLE*cl
    end if
    if (sl >= 0.0_DOUBLE) then
      f = [hl*unl, hl*unl**2 + pl, hl*unl*utl]
    else if (sr <= 0.0_DOUBLE) then
      f = [hr*unr, hr*unr**2 + pr, hr*unr*utr]
    else
      f = (sr*[hl*unl, hl*unl**2 + pl, hl*unl*utl] - sl*[hr*unr, hr*unr**2 + pr, hr*unr*utr] &
        + sl*sr*[hr - hl, hr*unr - hl*unl, hr*utr - hl*utl])/(sr - sl)
    end if
  end subroutine two_wave

  ! Cell velocities, 0 in a dry cell (h = 0).
  subroutine cell_velocities(mesh, sol, uc, vc)
    type(mesh_type), intent(in) :: mesh
    real(kind=DOUBLE), dimension(:, :), intent(in) :: sol
    real(kind=DOUBLE), dimension(:), intent(out) :: uc, vc
    integer(kind=ENTIER) :: k
    do k = 1, mesh%n_elems
      if (sol(1, k) > 0.0_DOUBLE) then
        uc(k) = sol(2, k)/sol(1, k)
        vc(k) = sol(3, k)/sol(1, k)
      else
        uc(k) = 0.0_DOUBLE
        vc(k) = 0.0_DOUBLE
      end if
    end do
  end subroutine cell_velocities

  ! Gradients of w = (eta, u, v) on owned cells. Nodal gradient G = M^-1 sum l n (w_r - w_l),
  ! M = sum l n (x_r - x_l) over the interior faces between two wet cells around the node
  ! (eta is undefined in a dry cell; exact for linear w), zero on boundary nodes. Cell
  ! gradient = sum vol_p G_p / (eps + |G_p|), normalised (subfveuler method 4, eps = (|K|/|dK|)^2). One factor
  ! per variable keeps h, u, v at the face centres in their neighbourhood bounds relaxed by 1 %
  ! (h: of h_min/h_max, so h >= 0; u, v: of the range), and h_face >= h_cell / 2; a shared factor
  ! let a round-off-level component (v in a 1D flow) set the limiting of all, and stalled steady states.
  ! First order (no gradient) where h varies by more than a factor 2 around the cell
  ! (h_min < h_max / 2): fronts and the vanishing water tail ahead of a dry front, where
  ! hu/h drifts at second order (scale-free criterion, no depth threshold).
  subroutine compute_gradients(mesh, sol, zb, uc, vc, gnod, grad)
    type(mesh_type), intent(in) :: mesh
    real(kind=DOUBLE), dimension(:, :), intent(in) :: sol
    real(kind=DOUBLE), dimension(:), intent(in) :: zb, uc, vc
    real(kind=DOUBLE), dimension(:, :, :), intent(out) :: gnod, grad
    real(kind=DOUBLE), parameter :: relax = 1e-2_DOUBLE
    real(kind=DOUBLE) :: eps
    integer(kind=ENTIER) :: i, j, k, m, v, f, l, r, e
    real(kind=DOUBLE), dimension(2, 2) :: mat
    real(kind=DOUBLE), dimension(2, 3) :: rhs
    real(kind=DOUBLE), dimension(3) :: dw, wsum
    real(kind=DOUBLE), dimension(2) :: n, dx
    real(kind=DOUBLE) :: det, wgt
    real(kind=DOUBLE), dimension(3) :: omega
    real(kind=DOUBLE), dimension(3) :: wmin, wmax, wc, dwf
    real(kind=DOUBLE), dimension(2) :: rng

    do v = 1, mesh%n_vert
      gnod(:, :, v) = 0.0_DOUBLE
      if (mesh%vert(v)%is_bound) cycle
      mat = 0.0_DOUBLE
      rhs = 0.0_DOUBLE
      do j = 1, mesh%vert(v)%n_faces_neigh
        f = mesh%vert(v)%face_neigh(j)
        l = mesh%face(f)%left_neigh
        r = mesh%face(f)%right_neigh
        if (r <= 0) cycle
        if (sol(1, l) <= 0.0_DOUBLE .or. sol(1, r) <= 0.0_DOUBLE) cycle
        n = mesh%face(f)%area*mesh%face(f)%norm(1:2)
        dx = mesh%elem(r)%coord(1:2) - mesh%elem(l)%coord(1:2)
        dw = [sol(1, r) + zb(r) - sol(1, l) - zb(l), uc(r) - uc(l), vc(r) - vc(l)]
        do k = 1, 2
          mat(k, :) = mat(k, :) + n(k)*dx
        end do
        do m = 1, 3
          rhs(:, m) = rhs(:, m) + n*dw(m)
        end do
      end do
      det = mat(1, 1)*mat(2, 2) - mat(1, 2)*mat(2, 1)
      if (det == 0.0_DOUBLE) cycle
      do m = 1, 3
        gnod(1, m, v) = (mat(2, 2)*rhs(1, m) - mat(1, 2)*rhs(2, m))/det
        gnod(2, m, v) = (mat(1, 1)*rhs(2, m) - mat(2, 1)*rhs(1, m))/det
      end do
    end do

    grad = 0.0_DOUBLE
    do i = 1, mesh%n_elems
      if (mesh%elem(i)%is_ghost) cycle
      ! combination eps scales with the local cell length |K| / |dK|
      eps = elem_length(mesh, i)**2
      wsum = 0.0_DOUBLE
      wmin = huge(1.0_DOUBLE)
      wmax = -huge(1.0_DOUBLE)
      do j = 1, mesh%elem(i)%n_vert
        v = mesh%elem(i)%vert(j)
        do m = 1, 3
          wgt = mesh%vert(v)%volume/(eps + norm2(gnod(:, m, v)))
          grad(:, m, i) = grad(:, m, i) + wgt*gnod(:, m, v)
          wsum(m) = wsum(m) + wgt
        end do
        do k = 1, mesh%vert(v)%n_elems_neigh
          e = mesh%vert(v)%elem_neigh(k)
          wmin = min(wmin, [sol(1, e), uc(e), vc(e)])
          wmax = max(wmax, [sol(1, e), uc(e), vc(e)])
        end do
      end do
      do m = 1, 3
        grad(:, m, i) = grad(:, m, i)/wsum(m)
      end do
      if (wmin(1) < 0.5_DOUBLE*wmax(1)) then
        grad(:, :, i) = 0.0_DOUBLE
        cycle
      end if
      wc = [sol(1, i), uc(i), vc(i)]
      rng = wmax(2:3) - wmin(2:3)
      wmin = [max((1.0_DOUBLE - relax)*wmin(1), 0.5_DOUBLE*wc(1)), wmin(2:3) - relax*rng]
      wmax = [(1.0_DOUBLE + relax)*wmax(1), wmax(2:3) + relax*rng]
      omega = 1.0_DOUBLE
      do j = 1, mesh%elem(i)%n_faces
        f = mesh%elem(i)%face(j)
        dwf = matmul(mesh%face(f)%coord(1:2) - mesh%elem(i)%coord(1:2), grad(:, :, i))
        do m = 1, 3
          if (dwf(m) < 0.0_DOUBLE) then
            omega(m) = min(omega(m), max(0.0_DOUBLE, (wc(m) - wmin(m))/(-dwf(m))))
          else if (dwf(m) > 0.0_DOUBLE) then
            omega(m) = min(omega(m), max(0.0_DOUBLE, (wmax(m) - wc(m))/dwf(m)))
          end if
        end do
      end do
      do m = 1, 3
        grad(:, m, i) = omega(m)*grad(:, m, i)
      end do
    end do
  end subroutine compute_gradients

  ! Face loop with Audusse reconstruction and boundary ghost states by BC kind; at second
  ! order, h and (u, v) are reconstructed at the face centre (grad h = grad eta), the
  ! velocity conservatively: u_f = u_c + (h_c/h_f) grad u . dx, so h_f u_f = (hu)_c +
  ! grad(hu) . dx is linear and the face states average back to the cell momentum.
  subroutine compute_residual(mesh, sol, zb, g, bck, bc_val, len_bc, uc, vc, second_order, grad, res, slam, qbc)
    type(mesh_type), intent(in) :: mesh
    real(kind=DOUBLE), dimension(:, :), intent(in) :: sol
    real(kind=DOUBLE), dimension(:), intent(in) :: zb, bc_val, uc, vc
    real(kind=DOUBLE), intent(in) :: g
    integer(kind=ENTIER), dimension(0:), intent(in) :: bck
    real(kind=DOUBLE), dimension(0:), intent(in) :: len_bc
    logical, intent(in) :: second_order
    real(kind=DOUBLE), dimension(:, :, :), intent(in) :: grad
    real(kind=DOUBLE), dimension(:, :), intent(out) :: res
    real(kind=DOUBLE), dimension(:), intent(out) :: slam
    real(kind=DOUBLE), dimension(0:), intent(out) :: qbc
    integer(kind=ENTIER) :: f, l, r, tag
    real(kind=DOUBLE), dimension(3) :: fh, wl, wr
    real(kind=DOUBLE) :: hl, hr, zl, zr, zf, hls, hrs, unl, utl, unr, utr, sl, sr, q, hg, nx, ny

    res = 0.0_DOUBLE
    slam = 0.0_DOUBLE
    qbc = 0.0_DOUBLE
    do f = 1, mesh%n_faces
      l = mesh%face(f)%left_neigh
      r = mesh%face(f)%right_neigh
      nx = mesh%face(f)%norm(1)
      ny = mesh%face(f)%norm(2)
      wl = reconstruct(sol(1, l), uc(l), vc(l), mesh%face(f)%coord(1:2) - mesh%elem(l)%coord(1:2), &
        grad(:, :, l), second_order)
      hl = wl(1)
      unl = wl(2)*nx + wl(3)*ny
      utl = wl(3)*nx - wl(2)*ny
      zl = zb(l)
      if (r > 0) then
        wr = reconstruct(sol(1, r), uc(r), vc(r), mesh%face(f)%coord(1:2) - mesh%elem(r)%coord(1:2), &
          grad(:, :, r), second_order)
        hr = wr(1)
        unr = wr(2)*nx + wr(3)*ny
        utr = wr(3)*nx - wr(2)*ny
        zr = zb(r)
      else
        tag = -r
        hr = hl
        unr = unl
        utr = utl
        zr = zl
        select case (bck(tag))
        case (BC_WALL)
          unr = -unl
        case (BC_DISCHARGE)
          ! imposed flux, unit discharge q = Q / L_inlet on every edge, wet or dry;
          ! depth at least critical (q^2/g)^(1/3), so the inflow speed stays bounded
          q = bc_val(tag)/len_bc(tag)
          hg = max(hl, (q**2/g)**(1.0_DOUBLE/3.0_DOUBLE))
          fh = [-q, q**2/hg + 0.5_DOUBLE*g*hg**2, 0.0_DOUBLE]
          call add_face(mesh, g, f, l, r, fh, hl, hl, hl, hl, mesh%face(f)%area*(q/hg + sqrt(g*hg)), &
            res, slam, qbc)
          cycle
        case (BC_LEVEL)
          hr = max(0.0_DOUBLE, bc_val(tag) - zl)
        end select
      end if
      zf = max(zl, zr)
      hls = max(0.0_DOUBLE, hl + zl - zf)
      hrs = max(0.0_DOUBLE, hr + zr - zf)
      call two_wave(g, hls, unl, utl, hrs, unr, utr, fh, sl, sr)
      call add_face(mesh, g, f, l, r, fh, hl, hls, hr, hrs, mesh%face(f)%area*max(abs(sl), abs(sr)), &
        res, slam, qbc)
    end do
  end subroutine compute_residual

  ! (h, u, v) at a face from the cell value, its gradients (eta, u, v) and dx = x_f - x_c.
  pure function reconstruct(h, u, v, dx, grad, second_order) result(w)
    real(kind=DOUBLE), intent(in) :: h, u, v
    real(kind=DOUBLE), dimension(2), intent(in) :: dx
    real(kind=DOUBLE), dimension(2, 3), intent(in) :: grad
    logical, intent(in) :: second_order
    real(kind=DOUBLE), dimension(3) :: w, dw
    w = [h, u, v]
    if (.not. second_order) return
    dw = matmul(dx, grad)
    w(1) = h + dw(1)
    if (w(1) > 0.0_DOUBLE) w(2:3) = [u, v] + h/w(1)*dw(2:3)
  end function reconstruct

  ! Adds the face flux (n, t frame) to its cells; each side adds g/2 (h^2 - h*^2) n,
  ! which makes the scheme well balanced for a lake at rest.
  subroutine add_face(mesh, g, f, l, r, fh, hl, hls, hr, hrs, lam, res, slam, qbc)
    type(mesh_type), intent(in) :: mesh
    real(kind=DOUBLE), intent(in) :: g
    integer(kind=ENTIER), intent(in) :: f, l, r
    real(kind=DOUBLE), dimension(3), intent(in) :: fh
    real(kind=DOUBLE), intent(in) :: hl, hls, hr, hrs, lam
    real(kind=DOUBLE), dimension(:, :), intent(inout) :: res
    real(kind=DOUBLE), dimension(:), intent(inout) :: slam
    real(kind=DOUBLE), dimension(0:), intent(inout) :: qbc
    real(kind=DOUBLE) :: fx, fy, c, nx, ny, len
    nx = mesh%face(f)%norm(1)
    ny = mesh%face(f)%norm(2)
    len = mesh%face(f)%area
    fx = fh(2)*nx - fh(3)*ny
    fy = fh(2)*ny + fh(3)*nx
    c = 0.5_DOUBLE*g*(hl**2 - hls**2)
    res(:, l) = res(:, l) - len*[fh(1), fx + c*nx, fy + c*ny]
    slam(l) = slam(l) + lam
    if (r > 0) then
      c = 0.5_DOUBLE*g*(hr**2 - hrs**2)
      res(:, r) = res(:, r) + len*[fh(1), fx + c*nx, fy + c*ny]
      slam(r) = slam(r) + lam
    else if (.not. mesh%elem(l)%is_ghost) then
      qbc(-r) = qbc(-r) + len*fh(1)
    end if
  end subroutine add_face

  ! Global CFL step: cfl * min over owned cells of area / sum(l |s|).
  ! Global CFL step dt; dtc = each cell's own CFL step if local_dt, else dt (dt for cells without waves).
  subroutine compute_dt(mesh, slam, cfl, local_dt, dt, dtc)
    type(mesh_type), intent(in) :: mesh
    real(kind=DOUBLE), dimension(:), intent(in) :: slam
    real(kind=DOUBLE), intent(in) :: cfl
    logical, intent(in) :: local_dt
    real(kind=DOUBLE), intent(out) :: dt
    real(kind=DOUBLE), dimension(:), intent(out) :: dtc
    integer(kind=ENTIER) :: k, ierr
    dt = huge(1.0_DOUBLE)
    do k = 1, mesh%n_elems
      if (slam(k) > 0.0_DOUBLE .and. .not. mesh%elem(k)%is_ghost) dt = min(dt, mesh%elem(k)%volume/slam(k))
    end do
    dt = cfl*dt
    call MPI_ALLREDUCE(MPI_IN_PLACE, dt, 1, MPI_DOUBLE_PRECISION, MPI_MIN, MPI_COMM_WORLD, ierr)
    dtc = dt
    if (local_dt) then
      do k = 1, mesh%n_elems
        if (slam(k) > 0.0_DOUBLE) dtc(k) = cfl*mesh%elem(k)%volume/slam(k)
      end do
    end if
  end subroutine compute_dt

  ! Explicit Euler on owned cells, Manning friction implicit in the discharge;
  ! n_neg, u_max, h_min: running diagnostics.
  subroutine update(mesh, g, manning, dtc, res, sol, n_neg, u_max, h_min)
    type(mesh_type), intent(in) :: mesh
    real(kind=DOUBLE), intent(in) :: g, manning
    real(kind=DOUBLE), dimension(:), intent(in) :: dtc
    real(kind=DOUBLE), dimension(:, :), intent(in) :: res
    real(kind=DOUBLE), dimension(:, :), intent(inout) :: sol
    integer(kind=ENTIER), intent(inout) :: n_neg
    real(kind=DOUBLE), intent(inout) :: u_max, h_min
    integer(kind=ENTIER) :: k
    real(kind=DOUBLE) :: h, speed
    do k = 1, mesh%n_elems
      if (mesh%elem(k)%is_ghost) cycle
      sol(:, k) = sol(:, k) + dtc(k)/mesh%elem(k)%volume*res(:, k)
      h = sol(1, k)
      if (h > 0.0_DOUBLE) then
        speed = sqrt(sol(2, k)**2 + sol(3, k)**2)/h
        if (manning > 0.0_DOUBLE) &
          sol(2:3, k) = sol(2:3, k)/(1.0_DOUBLE + dtc(k)*g*manning**2*speed/h**(4.0_DOUBLE/3.0_DOUBLE))
        u_max = max(u_max, speed)
        h_min = min(h_min, h)
      else
        if (h < 0.0_DOUBLE) n_neg = n_neg + 1
        sol(:, k) = 0.0_DOUBLE
      end if
    end do
  end subroutine update

  real(kind=DOUBLE) function total_volume(mesh, sol)
    type(mesh_type), intent(in) :: mesh
    real(kind=DOUBLE), dimension(:, :), intent(in) :: sol
    integer(kind=ENTIER) :: k, ierr
    total_volume = 0.0_DOUBLE
    do k = 1, mesh%n_elems
      if (.not. mesh%elem(k)%is_ghost) total_volume = total_volume + sol(1, k)*mesh%elem(k)%volume
    end do
    call MPI_ALLREDUCE(MPI_IN_PLACE, total_volume, 1, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
  end function total_volume

  ! residual.dat on rank 0, with a header naming the columns.
  subroutine open_residual_file(me, n_bc, bc_name, bck, append, fn)
    integer(kind=ENTIER), intent(in) :: me, n_bc
    character(len=*), dimension(:), intent(in) :: bc_name
    integer(kind=ENTIER), dimension(0:), intent(in) :: bck
    logical, intent(in) :: append
    integer(kind=ENTIER), intent(out) :: fn
    integer(kind=ENTIER) :: k
    fn = -1
    if (me /= 0) return
    if (append) then
      ! restart: iter starts again at 0 and the residuals are relative to the restarted run's maximum
      open (newunit=fn, file="residual.dat", status="unknown", position="append")
      write (fn, '(a)', advance='no') "# restart: iter from 0, maxima reset;"
    else
      open (newunit=fn, file="residual.dat", status="replace")
    end if
    write (fn, '(a)', advance='no') "# iter t wall_s res_h res_q res_h/max res_q/max"
    do k = 1, n_bc
      if (bck(k) /= BC_WALL) write (fn, '(a,a)', advance='no') " Q_", trim(bc_name(k))
    end do
    write (fn, *)
  end subroutine open_residual_file

  ! One residual.dat line: L2 residuals of h and (hu,hv), relative to their maximum, open-BC discharges.
  subroutine write_residual(me, fn, iter, t, wall, rnorm, rmax, n_bc, bck, qbc_loc)
    integer(kind=ENTIER), intent(in) :: me, fn, iter, n_bc
    real(kind=DOUBLE), intent(in) :: t, wall
    real(kind=DOUBLE), dimension(2), intent(in) :: rnorm, rmax
    integer(kind=ENTIER), dimension(0:), intent(in) :: bck
    real(kind=DOUBLE), dimension(0:), intent(in) :: qbc_loc
    real(kind=DOUBLE), dimension(0:size(qbc_loc) - 1) :: q
    integer(kind=ENTIER) :: k, ierr
    call MPI_ALLREDUCE(qbc_loc, q, size(q), MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
    if (me /= 0) return
    write (fn, '(i10,es16.8,es12.4,4es14.6)', advance='no') iter, t, wall, rnorm, rnorm/max(rmax, tiny(1.0_DOUBLE))
    do k = 1, n_bc
      if (bck(k) /= BC_WALL) write (fn, '(es15.7)', advance='no') q(k)
    end do
    write (fn, *)
    flush (fn)
  end subroutine write_residual

  ! Area-weighted L2 norms of dh/dt and |d(hu,hv)/dt| over the last full step (friction included).
  function step_norms(mesh, sol, sol0, dtc) result(r)
    type(mesh_type), intent(in) :: mesh
    real(kind=DOUBLE), dimension(:, :), intent(in) :: sol, sol0
    real(kind=DOUBLE), dimension(:), intent(in) :: dtc
    real(kind=DOUBLE), dimension(2) :: r
    integer(kind=ENTIER) :: k, ierr
    r = 0.0_DOUBLE
    do k = 1, mesh%n_elems
      if (mesh%elem(k)%is_ghost) cycle
      r(1) = r(1) + mesh%elem(k)%volume*((sol(1, k) - sol0(1, k))/dtc(k))**2
      r(2) = r(2) + mesh%elem(k)%volume*((sol(2, k) - sol0(2, k))**2 + (sol(3, k) - sol0(3, k))**2)/dtc(k)**2
    end do
    call MPI_ALLREDUCE(MPI_IN_PLACE, r, 2, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
    r = sqrt(r)
  end function step_norms

  ! Time, step, outgoing discharge of every non-wall BC (inflow negative), net discharge /
  ! inflow, and the residuals of h and (hu,hv) relative to their maximum over the run.
  subroutine print_status(me, iter, t, dt, n_bc, bc_name, bck, qbc_loc, rrel)
    integer(kind=ENTIER), intent(in) :: me, iter, n_bc
    real(kind=DOUBLE), intent(in) :: t, dt
    character(len=*), dimension(:), intent(in) :: bc_name
    integer(kind=ENTIER), dimension(0:), intent(in) :: bck
    real(kind=DOUBLE), dimension(0:), intent(in) :: qbc_loc
    real(kind=DOUBLE), dimension(2), intent(in) :: rrel
    integer(kind=ENTIER) :: k, ierr
    real(kind=DOUBLE) :: qnet, qin
    real(kind=DOUBLE), dimension(0:size(qbc_loc) - 1) :: qbc
    call MPI_ALLREDUCE(qbc_loc, qbc, size(qbc), MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
    qnet = 0.0_DOUBLE
    qin = 0.0_DOUBLE
    do k = 1, n_bc
      if (bck(k) == BC_WALL) cycle
      qnet = qnet + qbc(k)
      qin = qin - min(qbc(k), 0.0_DOUBLE)
    end do
    if (me /= 0) return
    write (*, '(a,i8,a,es12.5,a,es10.3)', advance='no') " it ", iter, "  t ", t, "  dt ", dt
    do k = 1, n_bc
      if (bck(k) /= BC_WALL) write (*, '(a,a,a,es11.4)', advance='no') "  Q_", trim(bc_name(k)), " ", qbc(k)
    end do
    if (qin > 0.0_DOUBLE) write (*, '(a,es10.3)', advance='no') "  |net|/in ", abs(qnet)/qin
    write (*, '(a,2es10.3)') "  res/max ", rrel
  end subroutine print_status

  subroutine write_output(mesh, sol, zb, prefix, k)
    use io_module
    type(mesh_type), intent(inout) :: mesh
    real(kind=DOUBLE), dimension(:, :), intent(in) :: sol
    real(kind=DOUBLE), dimension(:), intent(in) :: zb
    character(len=*), intent(in) :: prefix
    integer(kind=ENTIER), intent(in) :: k
    integer(kind=ENTIER) :: fn_vtu, fn_pvtu
    character(len=255) :: fname
    write (fname, '(a,a,i4.4)') trim(prefix), "_", k
    call open_file_vtu(mesh, fname, fn_vtu, fn_pvtu)
    call write_file_vtu_start_cell_data(mesh, fname, fn_vtu, fn_pvtu)
    call write_file_vtu_cell_scalar(mesh, fname, fn_vtu, fn_pvtu, sol(1, :), "h")
    call write_file_vtu_cell_scalar(mesh, fname, fn_vtu, fn_pvtu, sol(1, :) + zb, "eta")
    call write_file_vtu_cell_scalar(mesh, fname, fn_vtu, fn_pvtu, sol(2, :), "hu")
    call write_file_vtu_cell_scalar(mesh, fname, fn_vtu, fn_pvtu, sol(3, :), "hv")
    call write_file_vtu_cell_scalar(mesh, fname, fn_vtu, fn_pvtu, zb, "zb")
    call write_file_vtu_end_cell_data(mesh, fname, fn_vtu, fn_pvtu)
    call close_file_vtu(mesh, fname, fn_vtu, fn_pvtu)
  end subroutine write_output

  ! Owned cells at the final time: x y h u v zb, one file per rank.
  subroutine write_dat(mesh, sol, zb, prefix, me)
    type(mesh_type), intent(in) :: mesh
    real(kind=DOUBLE), dimension(:, :), intent(in) :: sol
    real(kind=DOUBLE), dimension(:), intent(in) :: zb
    character(len=*), intent(in) :: prefix
    integer(kind=ENTIER), intent(in) :: me
    integer(kind=ENTIER) :: k, fu
    character(len=255) :: fname
    write (fname, '(a,a,i4.4,a)') trim(prefix), "_final_", me, ".dat"
    open (newunit=fu, file=trim(fname), status="replace")
    do k = 1, mesh%n_elems
      if (mesh%elem(k)%is_ghost) cycle
      if (sol(1, k) > 0.0_DOUBLE) then
        write (fu, '(6es25.15e3)') mesh%elem(k)%coord(1:2), sol(:, k)/[1.0_DOUBLE, sol(1, k), sol(1, k)], zb(k)
      else
        write (fu, '(6es25.15e3)') mesh%elem(k)%coord(1:2), 0.0_DOUBLE, 0.0_DOUBLE, 0.0_DOUBLE, zb(k)
      end if
    end do
    close (fu)
  end subroutine write_dat
end program swe_main
