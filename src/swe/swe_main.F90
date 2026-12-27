! subfvswe: 2D shallow water on native 2D CGNS meshes (bathymetry = node z).
! First order FV, two_wave HLL (positivity, no wet/dry threshold), Audusse
! hydrostatic reconstruction, semi-implicit Manning; BCs: wall, transmissive,
! discharge (Q, m3/s, spread over the inlet edges by length), level (eta).
! The procedures only use their arguments (and the BC_* constants): movable to a module.
program swe_main
  use mpi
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
  real(kind=DOUBLE), dimension(:, :), allocatable :: sol, res
  real(kind=DOUBLE), dimension(:), allocatable :: z_vert, zb, slam, uc, vc
  real(kind=DOUBLE), dimension(0:MAX_BC) :: qbc, len_bc
  real(kind=DOUBLE) :: t, dt, t_out, vol0, t0, dt_min, u_max, h_min, t_loop, n_own

  character(len=255) :: meshfile_path = '', meshfile = 'mesh.cgns', init = 'riemann_x', prefix = 'swe'
  integer(kind=ENTIER) :: n_bc = 0, n_output = 1, n_iter_print = 1000
  character(len=255), dimension(MAX_BC) :: bc_name = '', bc_type = 'wall'
  real(kind=DOUBLE), dimension(MAX_BC) :: bc_val = 0.0_DOUBLE
  real(kind=DOUBLE) :: g = 9.81_DOUBLE, cfl = 0.9_DOUBLE, tmax = 1.0_DOUBLE, manning = 0.0_DOUBLE
  real(kind=DOUBLE) :: x0 = 0.0_DOUBLE, h_l = 1.0_DOUBLE, u_l = 0.0_DOUBLE, v_l = 0.0_DOUBLE
  real(kind=DOUBLE) :: h_r = 1.0_DOUBLE, u_r = 0.0_DOUBLE, v_r = 0.0_DOUBLE, eta0 = 1.0_DOUBLE
  namelist /INPUT_PARAM/ meshfile_path, meshfile, n_bc, bc_name, bc_type, bc_val, g, cfl, tmax, &
    manning, init, x0, h_l, u_l, v_l, h_r, u_r, v_r, eta0, n_output, prefix, n_iter_print

  call MPI_INIT(mpi_ierr)
  call MPI_COMM_RANK(MPI_COMM_WORLD, me, mpi_ierr)
  call MPI_COMM_SIZE(MPI_COMM_WORLD, num_procs, mpi_ierr)
  t0 = MPI_WTIME()
  open (newunit=funit, file="input_data.f", status="old")
  read (funit, nml=INPUT_PARAM)
  close (funit)

  ! mesh, bathymetry from the node z, flattened 2D geometry
  call read_mesh_msh(mesh, meshfile_path, meshfile, n_bc, bc_name, me, num_procs, mpi_send_recv)
  call build_mesh(mesh, num_procs, mpi_send_recv, .false., .false.)
  if (.not. mesh_is_2d(mesh)) call fatal("subfvswe needs a native 2D mesh (CGNS cell_dim = 2)")
  call mesh2d_extract_bathy(mesh, z_vert, zb)
  call compute_geometry_mesh(mesh, .false., .false., me, num_procs)
  call setup_bc(mesh, n_bc, bc_type, len_bc, bck)

  ne = mesh%n_elems
  allocate (sol(3, ne), res(3, ne), slam(ne), uc(ne), vc(ne))
  call init_sol(mesh, zb, init, x0, [h_l, u_l, v_l], [h_r, u_r, v_r], eta0, sol)
  call mpi_memory_exchange(mpi_send_recv, ne, 3_ENTIER, sol)
  vol0 = total_volume(mesh, sol)

  t = 0.0_DOUBLE
  iter = 0
  i_out = 0
  n_neg = 0
  dt_min = huge(1.0_DOUBLE)
  u_max = 0.0_DOUBLE
  h_min = huge(1.0_DOUBLE)
  call write_output(mesh, sol, zb, prefix, i_out)
  t_out = tmax/real(max(n_output, 1), DOUBLE)
  n_own = real(count(.not. mesh%elem(1:ne)%is_ghost), DOUBLE)
  call MPI_ALLREDUCE(MPI_IN_PLACE, n_own, 1, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, mpi_ierr)
  t_loop = MPI_WTIME()
  do while (t < tmax*(1.0_DOUBLE - 1e-12_DOUBLE))
    call compute_residual(mesh, sol, zb, g, bck, bc_val, len_bc, uc, vc, res, slam, qbc)
    dt = compute_dt(mesh, slam, cfl)
    dt_min = min(dt_min, dt)
    dt = min(dt, real(i_out + 1, DOUBLE)*t_out - t)
    call update(mesh, g, manning, dt, res, sol, n_neg, u_max, h_min)
    call mpi_memory_exchange(mpi_send_recv, ne, 3_ENTIER, sol)
    t = t + dt
    iter = iter + 1
    if (mod(iter, n_iter_print) == 0) call print_status(me, iter, t, dt, n_bc, bc_name, bck, qbc)
    if (t >= real(i_out + 1, DOUBLE)*t_out*(1.0_DOUBLE - 1e-12_DOUBLE)) then
      i_out = i_out + 1
      call write_output(mesh, sol, zb, prefix, i_out)
    end if
  end do

  t_loop = MPI_WTIME() - t_loop
  call print_status(me, iter, t, dt, n_bc, bc_name, bck, qbc)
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

  ! two_wave HLL (subfveuler, rho -> h, p -> g h^2/2, c = sqrt(g h)) in the face frame;
  ! -h du keeps h* > 0, a dry side (h = 0) takes the exact dry-front speed.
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
    ! lambda/h = max(c, sqrt((p_other - p)+/h), -du)
    if (hl > 0.0_DOUBLE) then
      sl = unl - max(cl, sqrt(max(0.0_DOUBLE, pr - pl)/hl), unl - unr)
    else
      sl = unr - 2.0_DOUBLE*cr
    end if
    if (hr > 0.0_DOUBLE) then
      sr = unr + max(cr, sqrt(max(0.0_DOUBLE, pl - pr)/hr), unl - unr)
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

  ! Face loop with Audusse reconstruction and boundary ghost states by BC kind;
  ! uc, vc: work arrays (cell velocities); qbc = outgoing discharge per BC.
  subroutine compute_residual(mesh, sol, zb, g, bck, bc_val, len_bc, uc, vc, res, slam, qbc)
    type(mesh_type), intent(in) :: mesh
    real(kind=DOUBLE), dimension(:, :), intent(in) :: sol
    real(kind=DOUBLE), dimension(:), intent(in) :: zb, bc_val
    real(kind=DOUBLE), intent(in) :: g
    integer(kind=ENTIER), dimension(0:), intent(in) :: bck
    real(kind=DOUBLE), dimension(0:), intent(in) :: len_bc
    real(kind=DOUBLE), dimension(:), intent(inout) :: uc, vc
    real(kind=DOUBLE), dimension(:, :), intent(out) :: res
    real(kind=DOUBLE), dimension(:), intent(out) :: slam
    real(kind=DOUBLE), dimension(0:), intent(out) :: qbc
    integer(kind=ENTIER) :: f, l, r, k, tag
    real(kind=DOUBLE), dimension(3) :: fh
    real(kind=DOUBLE) :: hl, hr, zl, zr, zf, hls, hrs, unl, utl, unr, utr, sl, sr, q, hg, nx, ny
    do k = 1, mesh%n_elems
      if (sol(1, k) > 0.0_DOUBLE) then
        uc(k) = sol(2, k)/sol(1, k)
        vc(k) = sol(3, k)/sol(1, k)
      else
        uc(k) = 0.0_DOUBLE
        vc(k) = 0.0_DOUBLE
      end if
    end do

    res = 0.0_DOUBLE
    slam = 0.0_DOUBLE
    qbc = 0.0_DOUBLE
    do f = 1, mesh%n_faces
      l = mesh%face(f)%left_neigh
      r = mesh%face(f)%right_neigh
      nx = mesh%face(f)%norm(1)
      ny = mesh%face(f)%norm(2)
      hl = sol(1, l)
      unl = uc(l)*nx + vc(l)*ny
      utl = vc(l)*nx - uc(l)*ny
      zl = zb(l)
      if (r > 0) then
        hr = sol(1, r)
        unr = uc(r)*nx + vc(r)*ny
        utr = vc(r)*nx - uc(r)*ny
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
  real(kind=DOUBLE) function compute_dt(mesh, slam, cfl) result(dt)
    type(mesh_type), intent(in) :: mesh
    real(kind=DOUBLE), dimension(:), intent(in) :: slam
    real(kind=DOUBLE), intent(in) :: cfl
    integer(kind=ENTIER) :: k, ierr
    dt = huge(1.0_DOUBLE)
    do k = 1, mesh%n_elems
      if (slam(k) > 0.0_DOUBLE .and. .not. mesh%elem(k)%is_ghost) dt = min(dt, mesh%elem(k)%volume/slam(k))
    end do
    dt = cfl*dt
    call MPI_ALLREDUCE(MPI_IN_PLACE, dt, 1, MPI_DOUBLE_PRECISION, MPI_MIN, MPI_COMM_WORLD, ierr)
  end function compute_dt

  ! Explicit Euler on owned cells, Manning friction implicit in the discharge;
  ! n_neg, u_max, h_min: running diagnostics.
  subroutine update(mesh, g, manning, dt, res, sol, n_neg, u_max, h_min)
    type(mesh_type), intent(in) :: mesh
    real(kind=DOUBLE), intent(in) :: g, manning, dt
    real(kind=DOUBLE), dimension(:, :), intent(in) :: res
    real(kind=DOUBLE), dimension(:, :), intent(inout) :: sol
    integer(kind=ENTIER), intent(inout) :: n_neg
    real(kind=DOUBLE), intent(inout) :: u_max, h_min
    integer(kind=ENTIER) :: k
    real(kind=DOUBLE) :: h, speed
    do k = 1, mesh%n_elems
      if (mesh%elem(k)%is_ghost) cycle
      sol(:, k) = sol(:, k) + dt/mesh%elem(k)%volume*res(:, k)
      h = sol(1, k)
      if (h > 0.0_DOUBLE) then
        speed = sqrt(sol(2, k)**2 + sol(3, k)**2)/h
        if (manning > 0.0_DOUBLE) &
          sol(2:3, k) = sol(2:3, k)/(1.0_DOUBLE + dt*g*manning**2*speed/h**(4.0_DOUBLE/3.0_DOUBLE))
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

  ! Time, step and outgoing discharge of every non-wall BC (inflow negative).
  subroutine print_status(me, iter, t, dt, n_bc, bc_name, bck, qbc)
    integer(kind=ENTIER), intent(in) :: me, iter, n_bc
    real(kind=DOUBLE), intent(in) :: t, dt
    character(len=*), dimension(:), intent(in) :: bc_name
    integer(kind=ENTIER), dimension(0:), intent(in) :: bck
    real(kind=DOUBLE), dimension(0:), intent(inout) :: qbc
    integer(kind=ENTIER) :: k, ierr
    call MPI_ALLREDUCE(MPI_IN_PLACE, qbc, size(qbc), MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
    if (me /= 0) return
    write (*, '(a,i8,a,es12.5,a,es10.3)', advance='no') " it ", iter, "  t ", t, "  dt ", dt
    do k = 1, n_bc
      if (bck(k) /= BC_WALL) write (*, '(a,a,a,es11.4)', advance='no') "  Q_", trim(bc_name(k)), " ", qbc(k)
    end do
    write (*, *)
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
