! subfvswe: 2D shallow water on native 2D CGNS meshes (bathymetry = node z),
! first-order FV, HLLC + Audusse hydrostatic reconstruction, semi-implicit Manning.
program swe_main
  use mpi
  use precision_module
  use mpi_module
  use mesh_module
  use mesh_reading_module
  use mesh_connectivity_module
  use mesh_geometry_module
  use mesh2d_geometry_module, only: mesh_is_2d, mesh2d_extract_bathy
  use io_module
  use swe_module
  implicit none

  integer, parameter :: MAX_BC = 32
  type(mesh_type) :: mesh
  type(mpi_send_recv_type) :: mpi_send_recv
  integer(kind=ENTIER) :: me, num_procs, mpi_ierr, funit, i, iter, i_out, n_neg, n_neg_tot
  real(kind=DOUBLE), dimension(:, :), allocatable :: sol, res
  real(kind=DOUBLE), dimension(:), allocatable :: z_vert, zb, slam
  real(kind=DOUBLE) :: t, dt, t_out, vol0, vol, t0
  ! run diagnostics: smallest CFL step (output steps excluded), largest velocity
  real(kind=DOUBLE) :: dt_cfl_min = huge(1.0_DOUBLE), u_max_run = 0.0_DOUBLE, h_pos_min = huge(1.0_DOUBLE)

  ! namelist
  character(len=255) :: meshfile_path = '', meshfile = 'mesh.cgns', init = 'riemann_x', prefix = 'swe'
  ! numerical flux: 'two_wave' (default) or 'hllc' (CuteFlow)
  character(len=255) :: flux = 'two_wave'
  integer(kind=ENTIER) :: n_bc = 0, n_output = 1, n_iter_print = 1000
  character(len=255), dimension(MAX_BC) :: bc_name = '', bc_type = 'wall'
  real(kind=DOUBLE) :: g = 9.81_DOUBLE, cfl = 0.9_DOUBLE, tmax = 1.0_DOUBLE
  real(kind=DOUBLE) :: manning = 0.0_DOUBLE
  real(kind=DOUBLE) :: x0 = 0.0_DOUBLE, h_l = 1.0_DOUBLE, u_l = 0.0_DOUBLE, v_l = 0.0_DOUBLE
  real(kind=DOUBLE) :: h_r = 1.0_DOUBLE, u_r = 0.0_DOUBLE, v_r = 0.0_DOUBLE
  real(kind=DOUBLE) :: xc = 0.0_DOUBLE, yc = 0.0_DOUBLE, radius = 1.0_DOUBLE, eta0 = 1.0_DOUBLE
  namelist /INPUT_PARAM/ meshfile_path, meshfile, n_bc, bc_name, bc_type, g, cfl, tmax, &
    manning, init, x0, h_l, u_l, v_l, h_r, u_r, v_r, xc, yc, radius, eta0, n_output, prefix, &
    n_iter_print, flux

  call MPI_INIT(mpi_ierr)
  call MPI_COMM_RANK(MPI_COMM_WORLD, me, mpi_ierr)
  call MPI_COMM_SIZE(MPI_COMM_WORLD, num_procs, mpi_ierr)
  t0 = MPI_WTIME()

  open (newunit=funit, file="input_data.f", status="old")
  read (funit, nml=INPUT_PARAM)
  close (funit)
  swe_g = g

  call read_mesh_msh(mesh, meshfile_path, meshfile, n_bc, bc_name, me, num_procs, mpi_send_recv)
  call build_mesh(mesh, num_procs, mpi_send_recv, .true., .false.)
  if (.not. mesh_is_2d(mesh)) then
    if (me == 0) print *, "subfvswe needs a native 2D mesh (CGNS cell_dim = 2)"
    error stop
  end if
  ! bathymetry from the node z, then the mesh is flattened
  call mesh2d_extract_bathy(mesh, z_vert, zb)
  call compute_geometry_mesh(mesh, .true., .false., me, num_procs)

  allocate (sol(3, mesh%n_elems), res(3, mesh%n_elems), slam(mesh%n_elems))
  call init_sol()
  call mpi_memory_exchange(mpi_send_recv, mesh%n_elems, 3_ENTIER, sol)
  vol0 = total_volume()

  t = 0.0_DOUBLE
  iter = 0
  i_out = 0
  n_neg_tot = 0
  call write_output(i_out)
  t_out = tmax/real(max(n_output, 1), DOUBLE)
  do while (t < tmax*(1.0_DOUBLE - 1e-12_DOUBLE))
    call compute_residual()
    dt = 1e30_DOUBLE
    do i = 1, mesh%n_elems
      if (.not. mesh%elem(i)%is_ghost .and. slam(i) > 0.0_DOUBLE) dt = min(dt, mesh%elem(i)%volume/slam(i))
    end do
    dt = cfl*dt
    call MPI_ALLREDUCE(MPI_IN_PLACE, dt, 1, MPI_DOUBLE_PRECISION, MPI_MIN, MPI_COMM_WORLD, mpi_ierr)
    dt_cfl_min = min(dt_cfl_min, dt)
    dt = min(dt, real(i_out + 1, DOUBLE)*t_out - t, tmax - t)
    call update(dt)
    call mpi_memory_exchange(mpi_send_recv, mesh%n_elems, 3_ENTIER, sol)
    t = t + dt
    iter = iter + 1
    if (me == 0 .and. mod(iter, n_iter_print) == 0) print '(a,i8,a,es12.5,a,es12.5)', " it ", iter, "  t ", t, "  dt ", dt
    if (t >= real(i_out + 1, DOUBLE)*t_out*(1.0_DOUBLE - 1e-12_DOUBLE)) then
      i_out = i_out + 1
      call write_output(i_out)
    end if
  end do

  vol = total_volume()
  call MPI_ALLREDUCE(MPI_IN_PLACE, n_neg_tot, 1, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, mpi_ierr)
  call MPI_ALLREDUCE(MPI_IN_PLACE, u_max_run, 1, MPI_DOUBLE_PRECISION, MPI_MAX, MPI_COMM_WORLD, mpi_ierr)
  call MPI_ALLREDUCE(MPI_IN_PLACE, h_pos_min, 1, MPI_DOUBLE_PRECISION, MPI_MIN, MPI_COMM_WORLD, mpi_ierr)
  call write_dat()
  if (me == 0) then
    print '(a,i0,a,es12.5,a,f9.3,a)', " [swe] ", iter, " iterations, t = ", t, ", wall ", MPI_WTIME() - t0, " s"
    print '(a,es23.15,a,es23.15,a,es10.2)', " [swe] volume initial ", vol0, " final ", vol, " rel. change ", &
      (vol - vol0)/max(vol0, tiny(1.0_DOUBLE))
    print '(a,es10.3,a,es10.3,a,es10.3,a,i0)', " [swe] min CFL dt ", dt_cfl_min, ", max |u| ", u_max_run, &
      ", min positive h ", h_pos_min, ", negative depths ", n_neg_tot
    if (n_neg_tot > 0) print '(a,i0,a)', achar(27)//"[33m [swe] warning: ", n_neg_tot, &
      " negative depths set to 0 (cell updates)"//achar(27)//"[0m"
  end if
  call MPI_FINALIZE(mpi_ierr)

contains

  subroutine init_sol()
    integer(kind=ENTIER) :: k
    real(kind=DOUBLE), dimension(2) :: x
    do k = 1, mesh%n_elems
      x = mesh%elem(k)%coord(1:2)
      select case (trim(init))
      case ('riemann_x')
        if (x(1) < x0) then
          sol(:, k) = h_l*[1.0_DOUBLE, u_l, v_l]
        else
          sol(:, k) = h_r*[1.0_DOUBLE, u_r, v_r]
        end if
      case ('circular_dam')
        if (norm2(x - [xc, yc]) < radius) then
          sol(:, k) = [h_l, 0.0_DOUBLE, 0.0_DOUBLE]
        else
          sol(:, k) = [h_r, 0.0_DOUBLE, 0.0_DOUBLE]
        end if
      case ('lake_at_rest')
        sol(:, k) = [max(0.0_DOUBLE, eta0 - zb(k)), 0.0_DOUBLE, 0.0_DOUBLE]
      case ('uniform')
        sol(:, k) = h_l*[1.0_DOUBLE, u_l, v_l]
      case default
        if (me == 0) print *, "unknown init: ", trim(init)
        error stop
      end select
    end do
  end subroutine init_sol

  ! Face loop: HLLC on hydrostatically reconstructed depths (Audusse), wall or
  ! transmissive ghost on boundaries; slam = sum of length * max wave speed.
  subroutine compute_residual()
    integer(kind=ENTIER) :: f, l, r, tag
    real(kind=DOUBLE), dimension(2) :: n, tg, vl, vr
    real(kind=DOUBLE), dimension(3) :: fl, fxy
    real(kind=DOUBLE) :: hl, hr, zl, zr, zf, hls, hrs, unl, utl, unr, utr, len, lam, sl, sr
    character(len=255) :: btype

    res = 0.0_DOUBLE
    slam = 0.0_DOUBLE
    do f = 1, mesh%n_faces
      l = mesh%face(f)%left_neigh
      r = mesh%face(f)%right_neigh
      n = mesh%face(f)%norm(1:2)
      tg = [-n(2), n(1)]
      len = mesh%face(f)%area
      hl = sol(1, l)
      vl = swe_velocity(sol(:, l))
      unl = dot_product(vl, n)
      utl = dot_product(vl, tg)
      zl = zb(l)
      if (r > 0) then
        hr = sol(1, r)
        vr = swe_velocity(sol(:, r))
        unr = dot_product(vr, n)
        utr = dot_product(vr, tg)
        zr = zb(r)
      else
        tag = -r
        btype = 'wall'
        if (tag >= 1 .and. tag <= n_bc) btype = bc_type(tag)
        hr = hl
        zr = zl
        utr = utl
        select case (trim(btype))
        case ('wall')
          unr = -unl
        case ('transmissive')
          unr = unl
        case default
          if (me == 0) print *, "unknown bc_type: ", trim(btype)
          error stop
        end select
      end if
      zf = max(zl, zr)
      hls = max(0.0_DOUBLE, hl + zl - zf)
      hrs = max(0.0_DOUBLE, hr + zr - zf)
      select case (trim(flux))
      case ('two_wave')
        call swe_two_wave(hls, unl, utl, hrs, unr, utr, fl, sl, sr)
        lam = max(abs(sl), abs(sr))
      case ('hllc')
        fl = swe_hllc(hls, unl, utl, hrs, unr, utr)
        lam = max(abs(unl) + sqrt(swe_g*hl), abs(unr) + sqrt(swe_g*hr))
      case default
        if (me == 0) print *, "unknown flux: ", trim(flux)
        error stop
      end select
      fxy = [fl(1), fl(2)*n(1) + fl(3)*tg(1), fl(2)*n(2) + fl(3)*tg(2)]
      ! each side adds g/2 (h^2 - h*^2) n: well balanced for a lake at rest
      res(:, l) = res(:, l) - len*(fxy + [0.0_DOUBLE, 0.5_DOUBLE*swe_g*(hl**2 - hls**2)*n])
      slam(l) = slam(l) + len*lam
      if (r > 0) then
        res(:, r) = res(:, r) + len*(fxy + [0.0_DOUBLE, 0.5_DOUBLE*swe_g*(hr**2 - hrs**2)*n])
        slam(r) = slam(r) + len*lam
      end if
    end do
  end subroutine compute_residual

  ! Explicit Euler on owned cells, then Manning friction implicit in the discharge.
  subroutine update(dtl)
    real(kind=DOUBLE), intent(in) :: dtl
    integer(kind=ENTIER) :: k
    real(kind=DOUBLE) :: speed
    do k = 1, mesh%n_elems
      if (mesh%elem(k)%is_ghost) cycle
      sol(:, k) = sol(:, k) + dtl/mesh%elem(k)%volume*res(:, k)
      if (sol(1, k) < 0.0_DOUBLE) then
        n_neg_tot = n_neg_tot + 1
        sol(1, k) = 0.0_DOUBLE
      end if
      if (sol(1, k) > 0.0_DOUBLE) then
        u_max_run = max(u_max_run, norm2(sol(2:3, k))/sol(1, k))
        h_pos_min = min(h_pos_min, sol(1, k))
      end if
      if (sol(1, k) <= 0.0_DOUBLE) then
        sol(2:3, k) = 0.0_DOUBLE
      else if (manning > 0.0_DOUBLE) then
        speed = norm2(sol(2:3, k))/sol(1, k)
        sol(2:3, k) = sol(2:3, k)/(1.0_DOUBLE + dtl*swe_g*manning**2*speed/sol(1, k)**(4.0_DOUBLE/3.0_DOUBLE))
      end if
    end do
  end subroutine update

  real(kind=DOUBLE) function total_volume()
    integer(kind=ENTIER) :: k
    total_volume = 0.0_DOUBLE
    do k = 1, mesh%n_elems
      if (.not. mesh%elem(k)%is_ghost) total_volume = total_volume + sol(1, k)*mesh%elem(k)%volume
    end do
    call MPI_ALLREDUCE(MPI_IN_PLACE, total_volume, 1, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, mpi_ierr)
  end function total_volume

  subroutine write_output(k)
    integer(kind=ENTIER), intent(in) :: k
    integer(kind=ENTIER) :: fn_vtu, fn_pvtu, j
    character(len=255) :: fname
    real(kind=DOUBLE), dimension(:, :), allocatable :: v
    allocate (v(2, mesh%n_elems))
    do j = 1, mesh%n_elems
      v(:, j) = swe_velocity(sol(:, j))
    end do
    write (fname, '(a,a,i4.4)') trim(prefix), "_", k
    call open_file_vtu(mesh, fname, fn_vtu, fn_pvtu)
    call write_file_vtu_start_cell_data(mesh, fname, fn_vtu, fn_pvtu)
    call write_file_vtu_cell_scalar(mesh, fname, fn_vtu, fn_pvtu, sol(1, :), "h")
    call write_file_vtu_cell_scalar(mesh, fname, fn_vtu, fn_pvtu, sol(1, :) + zb, "eta")
    call write_file_vtu_cell_scalar(mesh, fname, fn_vtu, fn_pvtu, v(1, :), "u")
    call write_file_vtu_cell_scalar(mesh, fname, fn_vtu, fn_pvtu, v(2, :), "v")
    call write_file_vtu_cell_scalar(mesh, fname, fn_vtu, fn_pvtu, zb, "zb")
    call write_file_vtu_end_cell_data(mesh, fname, fn_vtu, fn_pvtu)
    call close_file_vtu(mesh, fname, fn_vtu, fn_pvtu)
  end subroutine write_output

  ! Owned cells: x y h u v zb, one file per rank (final time).
  subroutine write_dat()
    integer(kind=ENTIER) :: k, fu
    character(len=255) :: fname
    real(kind=DOUBLE), dimension(2) :: v
    write (fname, '(a,a,i4.4,a)') trim(prefix), "_final_", me, ".dat"
    open (newunit=fu, file=trim(fname), status="replace")
    do k = 1, mesh%n_elems
      if (mesh%elem(k)%is_ghost) cycle
      v = swe_velocity(sol(:, k))
      write (fu, '(6es25.15e3)') mesh%elem(k)%coord(1:2), sol(1, k), v, zb(k)
    end do
    close (fu)
  end subroutine write_dat
end program swe_main
