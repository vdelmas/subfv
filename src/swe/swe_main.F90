! subfvswe: 2D shallow water on native 2D CGNS meshes (bathymetry = node z).
! First order FV, two_wave HLL (positivity, no wet/dry threshold), Audusse
! hydrostatic reconstruction, semi-implicit Manning; BCs: wall, transmissive,
! discharge (Q, m3/s), level (eta).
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
  implicit none

  integer, parameter :: MAX_BC = 32, BC_WALL = 1, BC_TRANSMISSIVE = 2, BC_DISCHARGE = 3, BC_LEVEL = 4
  type(mesh_type) :: mesh
  type(mpi_send_recv_type) :: mpi_send_recv
  integer(kind=ENTIER) :: me, num_procs, mpi_ierr, funit, i, iter, i_out, n_neg, ne, nf
  integer(kind=ENTIER), dimension(:), allocatable :: fl, fr
  integer(kind=ENTIER), dimension(0:MAX_BC) :: bck
  real(kind=DOUBLE), dimension(:, :), allocatable :: sol, res
  real(kind=DOUBLE), dimension(:), allocatable :: z_vert, zb, area, slam, nx, ny, flen, uc, vc
  real(kind=DOUBLE), dimension(0:MAX_BC) :: qbc, sec, len_bc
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
  call flatten_mesh()

  allocate (sol(3, ne), res(3, ne), slam(ne), uc(ne), vc(ne))
  call init_sol()
  call mpi_memory_exchange(mpi_send_recv, ne, 3_ENTIER, sol)
  vol0 = total_volume()

  t = 0.0_DOUBLE
  iter = 0
  i_out = 0
  n_neg = 0
  dt_min = huge(1.0_DOUBLE)
  u_max = 0.0_DOUBLE
  h_min = huge(1.0_DOUBLE)
  call write_output(i_out)
  t_out = tmax/real(max(n_output, 1), DOUBLE)
  n_own = real(count(.not. mesh%elem(1:ne)%is_ghost), DOUBLE)
  call MPI_ALLREDUCE(MPI_IN_PLACE, n_own, 1, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, mpi_ierr)
  t_loop = MPI_WTIME()
  do while (t < tmax*(1.0_DOUBLE - 1e-12_DOUBLE))
    call compute_residual()
    dt = huge(1.0_DOUBLE)
    do i = 1, ne
      if (slam(i) > 0.0_DOUBLE .and. .not. mesh%elem(i)%is_ghost) dt = min(dt, area(i)/slam(i))
    end do
    dt = cfl*dt
    call MPI_ALLREDUCE(MPI_IN_PLACE, dt, 1, MPI_DOUBLE_PRECISION, MPI_MIN, MPI_COMM_WORLD, mpi_ierr)
    dt_min = min(dt_min, dt)
    dt = min(dt, real(i_out + 1, DOUBLE)*t_out - t)
    call update(dt)
    call mpi_memory_exchange(mpi_send_recv, ne, 3_ENTIER, sol)
    t = t + dt
    iter = iter + 1
    if (mod(iter, n_iter_print) == 0) call print_status()
    if (t >= real(i_out + 1, DOUBLE)*t_out*(1.0_DOUBLE - 1e-12_DOUBLE)) then
      i_out = i_out + 1
      call write_output(i_out)
    end if
  end do

  t_loop = MPI_WTIME() - t_loop
  call print_status()
  call MPI_ALLREDUCE(MPI_IN_PLACE, n_neg, 1, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, mpi_ierr)
  call MPI_ALLREDUCE(MPI_IN_PLACE, u_max, 1, MPI_DOUBLE_PRECISION, MPI_MAX, MPI_COMM_WORLD, mpi_ierr)
  call MPI_ALLREDUCE(MPI_IN_PLACE, h_min, 1, MPI_DOUBLE_PRECISION, MPI_MIN, MPI_COMM_WORLD, mpi_ierr)
  vol0 = total_volume() - vol0
  call write_dat()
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
    if (me == 0) print *, achar(27)//"[31m[-] "//msg//achar(27)//"[0m"
    call MPI_ABORT(MPI_COMM_WORLD, 1, mpi_ierr)
  end subroutine fatal

  ! Flat geometry arrays for the time loop, BC kinds from the namelist strings.
  subroutine flatten_mesh()
    integer(kind=ENTIER) :: f, k, tag
    ne = mesh%n_elems
    nf = mesh%n_faces
    allocate (fl(nf), fr(nf), nx(nf), ny(nf), flen(nf), area(ne))
    do k = 1, ne
      area(k) = mesh%elem(k)%volume
    end do
    len_bc = 0.0_DOUBLE
    do f = 1, nf
      fl(f) = mesh%face(f)%left_neigh
      fr(f) = mesh%face(f)%right_neigh
      nx(f) = mesh%face(f)%norm(1)
      ny(f) = mesh%face(f)%norm(2)
      flen(f) = mesh%face(f)%area
      tag = -fr(f)
      if (fr(f) <= 0 .and. .not. mesh%elem(fl(f))%is_ghost) len_bc(tag) = len_bc(tag) + flen(f)
    end do
    call MPI_ALLREDUCE(MPI_IN_PLACE, len_bc, MAX_BC + 1, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, mpi_ierr)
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
  end subroutine flatten_mesh

  subroutine init_sol()
    integer(kind=ENTIER) :: k
    do k = 1, ne
      select case (trim(init))
      case ('riemann_x')
        if (mesh%elem(k)%coord(1) < x0) then
          sol(:, k) = h_l*[1.0_DOUBLE, u_l, v_l]
        else
          sol(:, k) = h_r*[1.0_DOUBLE, u_r, v_r]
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
  pure subroutine two_wave(hl, unl, utl, hr, unr, utr, f, sl, sr)
    real(kind=DOUBLE), intent(in) :: hl, unl, utl, hr, unr, utr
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

  ! Face loop with Audusse reconstruction; boundary ghost states by BC kind;
  ! qbc = outgoing discharge per BC, sec = wetted section of discharge inlets.
  subroutine compute_residual()
    integer(kind=ENTIER) :: f, l, r, k, tag
    real(kind=DOUBLE), dimension(3) :: fh
    real(kind=DOUBLE) :: hl, hr, zl, zr, zf, hls, hrs, unl, utl, unr, utr, sl, sr, lam, cl, cr, hc
    do k = 1, ne
      if (sol(1, k) > 0.0_DOUBLE) then
        uc(k) = sol(2, k)/sol(1, k)
        vc(k) = sol(3, k)/sol(1, k)
      else
        uc(k) = 0.0_DOUBLE
        vc(k) = 0.0_DOUBLE
      end if
    end do
    ! wetted section of each discharge inlet (CuteFlow: inflow velocity = Q / sum(L h))
    sec = 0.0_DOUBLE
    do f = 1, nf
      if (fr(f) <= 0) then
        if (bck(-fr(f)) == BC_DISCHARGE .and. .not. mesh%elem(fl(f))%is_ghost) &
          sec(-fr(f)) = sec(-fr(f)) + flen(f)*sol(1, fl(f))
      end if
    end do
    call MPI_ALLREDUCE(MPI_IN_PLACE, sec, MAX_BC + 1, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, mpi_ierr)

    res = 0.0_DOUBLE
    slam = 0.0_DOUBLE
    qbc = 0.0_DOUBLE
    do f = 1, nf
      l = fl(f)
      r = fr(f)
      hl = sol(1, l)
      unl = uc(l)*nx(f) + vc(l)*ny(f)
      utl = vc(l)*nx(f) - uc(l)*ny(f)
      zl = zb(l)
      if (r > 0) then
        hr = sol(1, r)
        unr = uc(r)*nx(f) + vc(r)*ny(f)
        utr = vc(r)*nx(f) - uc(r)*ny(f)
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
          utr = 0.0_DOUBLE
          if (sec(tag) > 0.0_DOUBLE) then
            unr = -bc_val(tag)/sec(tag)
          else
            ! dry inlet: critical depth of the imposed unit discharge
            hc = (bc_val(tag)**2/(g*len_bc(tag)**2))**(1.0_DOUBLE/3.0_DOUBLE)
            hr = hc
            unr = -sqrt(g*hc)
          end if
        case (BC_LEVEL)
          hr = max(0.0_DOUBLE, bc_val(tag) - zl)
        end select
      end if
      zf = max(zl, zr)
      hls = max(0.0_DOUBLE, hl + zl - zf)
      hrs = max(0.0_DOUBLE, hr + zr - zf)
      call two_wave(hls, unl, utl, hrs, unr, utr, fh, sl, sr)
      lam = flen(f)*max(abs(sl), abs(sr))
      ! each side adds g/2 (h^2 - h*^2) n: well balanced for a lake at rest
      cl = 0.5_DOUBLE*g*(hl**2 - hls**2)
      res(1, l) = res(1, l) - flen(f)*fh(1)
      res(2, l) = res(2, l) - flen(f)*(fh(2)*nx(f) - fh(3)*ny(f) + cl*nx(f))
      res(3, l) = res(3, l) - flen(f)*(fh(2)*ny(f) + fh(3)*nx(f) + cl*ny(f))
      slam(l) = slam(l) + lam
      if (r > 0) then
        cr = 0.5_DOUBLE*g*(hr**2 - hrs**2)
        res(1, r) = res(1, r) + flen(f)*fh(1)
        res(2, r) = res(2, r) + flen(f)*(fh(2)*nx(f) - fh(3)*ny(f) + cr*nx(f))
        res(3, r) = res(3, r) + flen(f)*(fh(2)*ny(f) + fh(3)*nx(f) + cr*ny(f))
        slam(r) = slam(r) + lam
      else if (.not. mesh%elem(l)%is_ghost) then
        qbc(-r) = qbc(-r) + flen(f)*fh(1)
      end if
    end do
  end subroutine compute_residual

  ! Explicit Euler on owned cells, Manning friction implicit in the discharge.
  subroutine update(dtl)
    real(kind=DOUBLE), intent(in) :: dtl
    integer(kind=ENTIER) :: k
    real(kind=DOUBLE) :: h, speed
    do k = 1, ne
      if (mesh%elem(k)%is_ghost) cycle
      sol(:, k) = sol(:, k) + dtl/area(k)*res(:, k)
      h = sol(1, k)
      if (h > 0.0_DOUBLE) then
        speed = sqrt(sol(2, k)**2 + sol(3, k)**2)/h
        if (manning > 0.0_DOUBLE) &
          sol(2:3, k) = sol(2:3, k)/(1.0_DOUBLE + dtl*g*manning**2*speed/h**(4.0_DOUBLE/3.0_DOUBLE))
        u_max = max(u_max, speed)
        h_min = min(h_min, h)
      else
        if (h < 0.0_DOUBLE) n_neg = n_neg + 1
        sol(:, k) = 0.0_DOUBLE
      end if
    end do
  end subroutine update

  real(kind=DOUBLE) function total_volume()
    integer(kind=ENTIER) :: k
    total_volume = 0.0_DOUBLE
    do k = 1, ne
      if (.not. mesh%elem(k)%is_ghost) total_volume = total_volume + sol(1, k)*area(k)
    end do
    call MPI_ALLREDUCE(MPI_IN_PLACE, total_volume, 1, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, mpi_ierr)
  end function total_volume

  ! Time, step and outgoing discharge of every non-wall BC (inflow negative).
  subroutine print_status()
    integer(kind=ENTIER) :: k
    call MPI_ALLREDUCE(MPI_IN_PLACE, qbc, MAX_BC + 1, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, mpi_ierr)
    if (me /= 0) return
    write (*, '(a,i8,a,es12.5,a,es10.3)', advance='no') " it ", iter, "  t ", t, "  dt ", dt
    do k = 1, n_bc
      if (bck(k) /= BC_WALL) write (*, '(a,a,a,es11.4)', advance='no') "  Q_", trim(bc_name(k)), " ", qbc(k)
    end do
    write (*, *)
  end subroutine print_status

  subroutine write_output(k)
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
  subroutine write_dat()
    integer(kind=ENTIER) :: k, fu
    character(len=255) :: fname
    write (fname, '(a,a,i4.4,a)') trim(prefix), "_final_", me, ".dat"
    open (newunit=fu, file=trim(fname), status="replace")
    do k = 1, ne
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
