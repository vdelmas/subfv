! Face-based finite volumes for the Euler equations : three_wave flux of subfveuler at the faces,
! domain preserving time step, conservative limitation of the high-order flux towards the first-order one.
module fastweno_euler_module
  use precision_module
  use mesh_module
  use mpi_module
  use fastweno_data_module
  use fastweno_recon_module
  implicit none

  real(kind=DOUBLE) :: time_recon = 0.0_DOUBLE, time_flux = 0.0_DOUBLE
  integer(kind=8) :: n_scaled = 0_8, n_limited = 0_8

  ! faces : neighbours, normal, area, quadrature
  integer(kind=ENTIER) :: nq = 1
  integer(kind=ENTIER), allocatable :: f_left(:), f_right(:), f_nq(:)
  integer(kind=ENTIER), allocatable :: act_face(:), act_cell(:)         ! faces of the owned cells, cells on their two sides
  integer(kind=ENTIER), allocatable :: c_ptr(:), c_face(:), c_side(:)   ! faces of the cells, side 1 = left
  real(kind=DOUBLE), allocatable :: f_norm(:, :), f_area(:), f_xq(:, :, :), f_wq(:, :)
  real(kind=DOUBLE), allocatable :: uq(:, :, :, :), flux_lo(:, :), flux_ho(:, :)

contains
  pure function primit_to_conserv(w) result(u)
    implicit none
    real(kind=DOUBLE), dimension(5), intent(in) :: w
    real(kind=DOUBLE), dimension(5) :: u
    u(1) = w(1)
    u(2:4) = w(1)*w(2:4)
    u(5) = w(5)/(gamma - 1.0_DOUBLE) + 0.5_DOUBLE*w(1)*(w(2)**2 + w(3)**2 + w(4)**2)
  end function primit_to_conserv

  pure function conserv_to_primit(u) result(w)
    implicit none
    real(kind=DOUBLE), dimension(5), intent(in) :: u
    real(kind=DOUBLE), dimension(5) :: w
    w(1) = u(1)
    w(2:4) = u(2:4)/u(1)
    w(5) = (gamma - 1.0_DOUBLE)*(u(5) - 0.5_DOUBLE*(u(2)**2 + u(3)**2 + u(4)**2)/u(1))
  end function conserv_to_primit

  pure function int_energy(u) result(e)   ! rho e
    implicit none
    real(kind=DOUBLE), dimension(5), intent(in) :: u
    real(kind=DOUBLE) :: e
    e = u(5) - 0.5_DOUBLE*(u(2)**2 + u(3)**2 + u(4)**2)/u(1)
  end function int_energy

  pure function admissible(u) result(ok)
    implicit none
    real(kind=DOUBLE), dimension(5), intent(in) :: u
    logical :: ok
    ok = .false.
    if (u(1) > 1e-14_DOUBLE) ok = int_energy(u) > 1e-14_DOUBLE
  end function admissible

  ! same solver as three_wave in src/ns/ns_euler_rs_module.F90
  pure subroutine three_wave(sol_w_l, sol_w_r, n, flux, sl, sr)
    implicit none
    real(kind=DOUBLE), dimension(5), intent(in) :: sol_w_l, sol_w_r
    real(kind=DOUBLE), dimension(3), intent(in) :: n
    real(kind=DOUBLE), dimension(5), intent(out) :: flux
    real(kind=DOUBLE), intent(out) :: sl, sr

    real(kind=DOUBLE) :: rhol, rhor, vn_l, vn_r, pl, pr, el, er, al, ar
    real(kind=DOUBLE) :: v_et, rhol_et, rhor_et, pl_bar, pr_bar, lambda_l, lambda_r
    real(kind=DOUBLE), dimension(5) :: sol_l, sol_r, fl, fr, sol_l_et, sol_r_et

    rhol = sol_w_l(1); pl = sol_w_l(5)
    vn_l = dot_product(sol_w_l(2:4), n)
    sol_l = primit_to_conserv(sol_w_l)
    el = sol_l(5)/rhol
    al = sqrt(gamma*pl/rhol)

    rhor = sol_w_r(1); pr = sol_w_r(5)
    vn_r = dot_product(sol_w_r(2:4), n)
    sol_r = primit_to_conserv(sol_w_r)
    er = sol_r(5)/rhor
    ar = sqrt(gamma*pr/rhor)

    fl(1)   = vn_l*sol_l(1)
    fl(2:4) = vn_l*sol_l(2:4) + pl*n
    fl(5)   = (sol_l(5) + pl)*vn_l

    fr(1)   = vn_r*sol_r(1)
    fr(2:4) = vn_r*sol_r(2:4) + pr*n
    fr(5)   = (sol_r(5) + pr)*vn_r

    lambda_l = max(al*rhol, sqrt(rhol*max(0.0_DOUBLE, pr - pl)), -rhol*(vn_r - vn_l))
    lambda_r = max(ar*rhor, sqrt(rhor*max(0.0_DOUBLE, pl - pr)), -rhor*(vn_r - vn_l))
    v_et = (lambda_l*vn_l + lambda_r*vn_r - (pr - pl))/(lambda_r + lambda_l)

    rhol_et = 1.0_DOUBLE/(1.0_DOUBLE/rhol + (v_et - vn_l)/lambda_l)
    pl_bar = pl - lambda_l*(v_et - vn_l)
    sol_l_et(1)   = rhol_et
    sol_l_et(2:4) = rhol_et*(sol_w_l(2:4) + (v_et - vn_l)*n)
    sol_l_et(5)   = rhol_et*(el + (pl*vn_l - pl_bar*v_et)/lambda_l)

    rhor_et = 1.0_DOUBLE/(1.0_DOUBLE/rhor + (vn_r - v_et)/lambda_r)
    pr_bar = pr + lambda_r*(v_et - vn_r)
    sol_r_et(1)   = rhor_et
    sol_r_et(2:4) = rhor_et*(sol_w_r(2:4) + (v_et - vn_r)*n)
    sol_r_et(5)   = rhor_et*(er + (pr_bar*v_et - pr*vn_r)/lambda_r)

    sl = vn_l - lambda_l/rhol
    sr = vn_r + lambda_r/rhor

    flux = 0.5_DOUBLE*(fl + fr) - 0.5_DOUBLE* &
      (abs(sl)*(sol_l_et - sol_l) + abs(v_et)*(sol_r_et - sol_l_et) + abs(sr)*(sol_r - sol_r_et))
  end subroutine three_wave

  ! exact solutions : isentropic vortex (as in subfvns), density wave, incident shock of the double Mach reflection
  pure subroutine sol_exact(x, t, w)
    implicit none
    real(kind=DOUBLE), intent(in) :: x(3), t
    real(kind=DOUBLE), intent(out) :: w(5)
    real(kind=DOUBLE), parameter :: beta = 5.0_DOUBLE
    real(kind=DOUBLE) :: r, y(2)

    if (init_dmr) then     ! Mach 10 shock at 60 degrees, foot at x = 1/6
      if (x(1) < 1.0_DOUBLE/6.0_DOUBLE + (x(2) + 20.0_DOUBLE*t)/sqrt(3.0_DOUBLE)) then
        w = (/8.0_DOUBLE, 4.125_DOUBLE*sqrt(3.0_DOUBLE), -4.125_DOUBLE, 0.0_DOUBLE, 116.5_DOUBLE/)
      else
        w = (/1.4_DOUBLE, 0.0_DOUBLE, 0.0_DOUBLE, 0.0_DOUBLE, 1.0_DOUBLE/)
      end if
    else if (init_wave .and. ndim == 2) then
      w = (/1.0_DOUBLE + 0.2_DOUBLE*sin(pi*(x(1) + x(2) - t)), 0.5_DOUBLE, 0.5_DOUBLE, 0.0_DOUBLE, 1.0_DOUBLE/)
    else if (init_wave) then
      w = (/1.0_DOUBLE + 0.2_DOUBLE*sin(pi*(x(1) + x(2) + x(3) - 1.5_DOUBLE*t)), &
        0.5_DOUBLE, 0.5_DOUBLE, 0.5_DOUBLE, 1.0_DOUBLE/)
    else
      y = x(1:2) - vortex_vel(1:2)*t
      r = y(1)**2 + y(2)**2
      w(1) = (1.0_DOUBLE - ((gamma - 1.0_DOUBLE)*beta**2)/(8.0_DOUBLE*gamma*pi**2)*exp(1.0_DOUBLE - r)) &
        **(1.0_DOUBLE/(gamma - 1.0_DOUBLE))
      w(2) = vortex_vel(1) - y(2)*beta/(2.0_DOUBLE*pi)*exp(0.5_DOUBLE*(1.0_DOUBLE - r))
      w(3) = vortex_vel(2) + y(1)*beta/(2.0_DOUBLE*pi)*exp(0.5_DOUBLE*(1.0_DOUBLE - r))
      w(4) = 0.0_DOUBLE
      w(5) = w(1)**gamma
    end if
  end subroutine sol_exact

  subroutine compute_right_state(re, x, n, t, w_l, w_r)
    implicit none
    integer(kind=ENTIER), intent(in) :: re
    real(kind=DOUBLE), intent(in) :: x(3), n(3), t, w_l(5)
    real(kind=DOUBLE), intent(out) :: w_r(5)
    integer(kind=ENTIER) :: id

    id = BC_WALL
    if (re < 0) id = bc_id(-re)
    select case (id)
    case (BC_WALL)
      w_r = w_l
      w_r(2:4) = w_l(2:4) - 2.0_DOUBLE*dot_product(w_l(2:4), n)*n
    case (BC_FREESTREAM)
      w_r = bc_val(:, -re)
    case (BC_OUTFLOWSUPERSONIC)
      w_r = w_l
    case (BC_EXACT)
      call sol_exact(x, t, w_r)
    end select
  end subroutine compute_right_state

  subroutine init_faces(mesh)
    use quadrature_module
    implicit none
    type(mesh_type), intent(in) :: mesh
    integer(kind=ENTIER) :: f, k, nv, iq
    real(kind=DOUBLE) :: coords(3, 4)
    logical, allocatable :: cell_side(:)
    real(kind=DOUBLE), allocatable :: g(:), wg(:)
    real(kind=DOUBLE), allocatable :: pts(:, :), wts(:)

    allocate(f_left(mesh%n_faces), f_right(mesh%n_faces), f_nq(mesh%n_faces))
    allocate(f_norm(3, mesh%n_faces), f_area(mesh%n_faces), flux_lo(5, mesh%n_faces))
    do f = 1, mesh%n_faces
      f_left(f) = mesh%face(f)%left_neigh; f_right(f) = mesh%face(f)%right_neigh
      f_norm(:, f) = mesh%face(f)%norm; f_area(f) = mesh%face(f)%area
    end do
    allocate(cell_side(mesh%n_elems)); cell_side = .false.; allocate(act_face(0), act_cell(0))
    do k = 1, 2     ! faces with an owned cell : the only ones needed, whatever the number of ghost layers
      iq = 0
      do f = 1, mesh%n_faces
        if (mesh%elem(f_left(f))%is_ghost) then
          if (f_right(f) <= 0) cycle
          if (mesh%elem(f_right(f))%is_ghost) cycle
        end if
        iq = iq + 1
        if (k == 1) cycle
        act_face(iq) = f; cell_side(f_left(f)) = .true.
        if (f_right(f) > 0) cell_side(f_right(f)) = .true.
      end do
      if (k == 1) then
        deallocate(act_face); allocate(act_face(iq))
      end if
    end do
    act_cell = pack((/(k, k = 1, mesh%n_elems)/), cell_side)
    if (recon_id == RECON_O1) return

    allocate(c_ptr(mesh%n_elems + 1)); c_ptr(1) = 1
    do k = 1, mesh%n_elems
      c_ptr(k + 1) = c_ptr(k) + mesh%elem(k)%n_faces
    end do
    allocate(c_face(c_ptr(mesh%n_elems + 1) - 1), c_side(c_ptr(mesh%n_elems + 1) - 1))
    do k = 1, mesh%n_elems
      c_face(c_ptr(k):c_ptr(k + 1) - 1) = mesh%elem(k)%face(1:mesh%elem(k)%n_faces)
      do f = c_ptr(k), c_ptr(k + 1) - 1
        c_side(f) = merge(1, 2, f_left(c_face(f)) == k)
      end do
    end do

    ! exact for the degree of the traces on planar faces (3 : rule of degree 4, positive weights), weights of sum 1
    if (ndim == 2) then     ! edges : Gauss-Legendre, exact for degree 2 nq - 1 >= degree
      nq = max(2, degree/2 + 1)
      allocate(f_xq(3, nq, mesh%n_faces), f_wq(nq, mesh%n_faces), g(nq), wg(nq))
      allocate(uq(5, nq, 2, mesh%n_faces), flux_ho(5, mesh%n_faces))
      call gauss(nq, g, wg)
      f_nq = nq
      do f = 1, mesh%n_faces
        do k = 1, nq
          f_xq(:, k, f) = (1.0_DOUBLE - g(k))*mesh%vert(mesh%face(f)%vert(1))%coord + g(k)*mesh%vert(mesh%face(f)%vert(2))%coord
        end do
        f_wq(:, f) = wg
      end do
      return
    end if
    iq = merge(4, max(2, degree), degree == 3)
    do f = 1, mesh%n_faces
      nv = mesh%face(f)%n_vert
      if (nv < 3 .or. nv > 4) then
        print *, "ERROR: high order needs triangular or quadrangular faces, n_vert =", nv
        error stop
      end if
      nq = max(nq, n_face_quad_pts(nv, iq))
    end do
    allocate(f_xq(3, nq, mesh%n_faces), f_wq(nq, mesh%n_faces))
    allocate(uq(5, nq, 2, mesh%n_faces), flux_ho(5, mesh%n_faces))
    do f = 1, mesh%n_faces
      nv = mesh%face(f)%n_vert
      do k = 1, nv
        coords(:, k) = mesh%vert(mesh%face(f)%vert(k))%coord
      end do
      f_nq(f) = n_face_quad_pts(nv, iq)
      call face_quad_pts(nv, coords(:, 1:nv), iq, pts, wts)
      f_xq(:, 1:f_nq(f), f) = pts(:, 1:f_nq(f))
      f_wq(1:f_nq(f), f) = wts(1:f_nq(f))/sum(wts(1:f_nq(f)))
    end do
  end subroutine init_faces

  ! first-order fluxes ; sum_lambda gives the domain preserving time step |c|/sum_lambda
  subroutine compute_flux_lo(mesh, sol, t, sum_lambda)
    implicit none
    type(mesh_type), intent(in) :: mesh
    real(kind=DOUBLE), intent(in) :: sol(5, mesh%n_elems), t
    real(kind=DOUBLE), intent(out) :: sum_lambda(mesh%n_elems)
    integer(kind=ENTIER) :: f, ia, le, re
    real(kind=DOUBLE) :: w_l(5), w_r(5), sl, sr

    sum_lambda = 1e-12_DOUBLE
    do ia = 1, size(act_face)
      f = act_face(ia)
      le = f_left(f); re = f_right(f)
      w_l = conserv_to_primit(sol(:, le))
      if (re > 0) then
        w_r = conserv_to_primit(sol(:, re))
      else
        call compute_right_state(re, mesh%face(f)%coord, f_norm(:, f), t, w_l, w_r)
      end if
      call three_wave(w_l, w_r, f_norm(:, f), flux_lo(:, f), sl, sr)
      sum_lambda(le) = sum_lambda(le) + f_area(f)*max(0.0_DOUBLE, -sl)
      if (re > 0) sum_lambda(re) = sum_lambda(re) + f_area(f)*max(0.0_DOUBLE, sr)
    end do
  end subroutine compute_flux_lo

  ! high-order fluxes : point values, scaling of the cell polynomial to admissible point values, quadrature
  subroutine compute_flux_ho(mesh, sol, poly, t)
    implicit none
    type(mesh_type), intent(in) :: mesh
    real(kind=DOUBLE), intent(in) :: sol(5, mesh%n_elems), poly(nk, 5, mesh%n_elems), t
    integer(kind=ENTIER), parameter :: MP = 256
    real(kind=DOUBLE), parameter :: MIN_FRAC = 1e-3_DOUBLE   ! rho, rho e kept above this fraction of their mean
    integer(kind=ENTIER) :: c, ia, j, f, q, v, le, re, n, i, n0
    real(kind=DOUBLE) :: d1, phi(MP, 0:nk), y(MP, 3), u(MP, 5), ub(5), x(3)
    real(kind=DOUBLE) :: w_l(5), w_r(5), flux(5), sl, sr, theta, e0

    do ia = 1, size(act_cell)
      c = act_cell(ia)
      n = 0; x = xc(:, c); ub = sol(:, c)
      do j = c_ptr(c), c_ptr(c + 1) - 1
        f = c_face(j)
        do q = 1, f_nq(f)
          n = n + 1
          y(n, :) = (f_xq(:, q, f) - x)/h_ref
        end do
      end do
      phi(1:n, 0) = 1.0_DOUBLE; u(1:n, :) = 0.0_DOUBLE
      do i = 1, nk
        phi(1:n, i) = phi(1:n, mul_i(i))*y(1:n, mul_d(i))
      end do
      do v = 1, 5
        do i = 1, nk
          u(1:n, v) = u(1:n, v) + (phi(1:n, i) - mc(i, c))*poly(i, v, c)
        end do
      end do
      ! theta : every point value ub + theta u admissible (rho e is a concave function of the state)
      theta = 1.0_DOUBLE
      do i = 1, n
        if (ub(1) + theta*u(i, 1) < MIN_FRAC*ub(1)) theta = (1.0_DOUBLE - MIN_FRAC)*ub(1)/(-u(i, 1))
      end do
      e0 = int_energy(ub)
      do i = 1, n
        d1 = int_energy(ub + theta*u(i, :))
        if (d1 < MIN_FRAC*e0) theta = theta*(1.0_DOUBLE - MIN_FRAC)*e0/(e0 - d1)
      end do
      if (theta < 1.0_DOUBLE .and. .not. mesh%elem(c)%is_ghost) n_scaled = n_scaled + 1
      n0 = 0
      do j = c_ptr(c), c_ptr(c + 1) - 1
        f = c_face(j)
        do v = 1, 5
          do q = 1, f_nq(f)
            uq(v, q, c_side(j), f) = ub(v) + theta*u(n0 + q, v)
          end do
        end do
        n0 = n0 + f_nq(f)
      end do
    end do

    do ia = 1, size(act_face)
      f = act_face(ia)
      le = f_left(f); re = f_right(f)
      flux_ho(:, f) = 0.0_DOUBLE
      do q = 1, f_nq(f)
        w_l = conserv_to_primit(uq(:, q, 1, f))
        if (re > 0) then
          w_r = conserv_to_primit(uq(:, q, 2, f))
        else
          call compute_right_state(re, f_xq(:, q, f), f_norm(:, f), t, w_l, w_r)
        end if
        call three_wave(w_l, w_r, f_norm(:, f), flux, sl, sr)
        flux_ho(:, f) = flux_ho(:, f) + f_wq(q, f)*flux
      end do
    end do
  end subroutine compute_flux_ho

  ! du = -1/|c| sum_f A_f F_f
  subroutine flux_balance(mesh, flux, du)
    implicit none
    type(mesh_type), intent(in) :: mesh
    real(kind=DOUBLE), intent(in) :: flux(5, mesh%n_faces)
    real(kind=DOUBLE), intent(out) :: du(5, mesh%n_elems)
    integer(kind=ENTIER) :: f, ia, c

    du = 0.0_DOUBLE
    do ia = 1, size(act_face)
      f = act_face(ia)
      du(:, f_left(f)) = du(:, f_left(f)) - f_area(f)*flux(:, f)
      if (f_right(f) > 0) du(:, f_right(f)) = du(:, f_right(f)) + f_area(f)*flux(:, f)
    end do
    do c = 1, mesh%n_elems
      du(:, c) = du(:, c)/mesh%elem(c)%volume
    end do
  end subroutine flux_balance

  ! F = F_lo + omega_f (F_ho - F_lo), one omega per face hence conservative : with n faces in cell c,
  ! u^{n+1} = 1/n sum_f [u_lo - n dt/|c| A_f omega_f (F_ho - F_lo)], every bracket is made admissible
  subroutine limit_flux(mesh, u_lo, dt, mpi_send_recv, num_procs)
    implicit none
    type(mesh_type), intent(in) :: mesh
    real(kind=DOUBLE), intent(inout) :: u_lo(5, mesh%n_elems)
    real(kind=DOUBLE), intent(in) :: dt
    type(mpi_send_recv_type), intent(inout) :: mpi_send_recv
    integer(kind=ENTIER), intent(in) :: num_procs
    integer(kind=ENTIER) :: f, ia, k, c, it
    real(kind=DOUBLE) :: omega, df(5), s

    if (num_procs > 1) call mpi_memory_exchange(mpi_send_recv, mesh%n_elems, 5, u_lo)
    do ia = 1, size(act_face)
      f = act_face(ia)
      omega = 1.0_DOUBLE
      do k = 1, 2
        c = merge(f_left(f), f_right(f), k == 1)
        if (c <= 0) cycle
        s = merge(-1.0_DOUBLE, 1.0_DOUBLE, k == 1)
        df = s*mesh%elem(c)%n_faces*dt/mesh%elem(c)%volume*f_area(f)*(flux_ho(:, f) - flux_lo(:, f))
        do it = 1, 60
          if (admissible(u_lo(:, c) + omega*df)) exit
          omega = 0.8_DOUBLE*omega
        end do
        if (it > 60) omega = 0.0_DOUBLE
      end do
      if (omega < 1.0_DOUBLE) n_limited = n_limited + 1
      flux_ho(:, f) = flux_lo(:, f) + omega*(flux_ho(:, f) - flux_lo(:, f))
    end do
  end subroutine limit_flux

  ! forward Euler step u_new = sol + dt L(sol), dt = dt_rk/6 in SSPRK(10,4) ; dt_rk is computed here when set_dt
  subroutine euler_step(mesh, sol, poly, u_new, sum_lambda, t, dt_rk, set_dt, mpi_send_recv, num_procs)
    use mpi
    implicit none
    type(mesh_type), intent(in) :: mesh
    real(kind=DOUBLE), intent(in) :: sol(5, mesh%n_elems), t
    real(kind=DOUBLE), intent(inout) :: poly(:, :, :), u_new(5, mesh%n_elems), sum_lambda(mesh%n_elems), dt_rk
    logical, intent(in) :: set_dt
    type(mpi_send_recv_type), intent(inout) :: mpi_send_recv
    integer(kind=ENTIER), intent(in) :: num_procs
    integer(kind=ENTIER) :: c, n_bad
    integer :: mpi_ierr
    real(kind=DOUBLE) :: t0, t1, dt
    logical :: lo_done

    lo_done = .false.
    if (set_dt .or. recon_id == RECON_O1) then
      call compute_flux_lo(mesh, sol, t, sum_lambda); lo_done = .true.
    end if
    if (set_dt) then
      dt = huge(1.0_DOUBLE)
      do c = 1, mesh%n_elems
        if (.not. mesh%elem(c)%is_ghost) dt = min(dt, mesh%elem(c)%volume/sum_lambda(c))
      end do
      dt = cfl*dt
      if (recon_id /= RECON_O1 .and. nrk == 10) dt = 6.0_DOUBLE*dt   ! SSP coefficient
      if (dt_fixed > 0.0_DOUBLE) dt = dt_fixed
      call MPI_ALLREDUCE(MPI_IN_PLACE, dt, 1, MPI_DOUBLE, MPI_MIN, MPI_COMM_WORLD, mpi_ierr)
      dt_rk = min(tmax - t + 1e-12_DOUBLE, dt)
    end if
    dt = dt_rk
    if (recon_id /= RECON_O1 .and. nrk == 10) dt = dt_rk/6.0_DOUBLE

    if (recon_id == RECON_O1) then
      call flux_balance(mesh, flux_lo, u_new)
      u_new = sol + dt*u_new
    else
      t0 = MPI_WTIME()
      call reconstruct(mesh, sol, poly, mpi_send_recv, num_procs)
      t1 = MPI_WTIME(); time_recon = time_recon + t1 - t0
      call compute_flux_ho(mesh, sol, poly, t)
      call flux_balance(mesh, flux_ho, u_new)
      u_new = sol + dt*u_new
      n_bad = 0
      do c = 1, mesh%n_elems
        if (mesh%elem(c)%is_ghost) cycle
        if (.not. admissible(u_new(:, c))) n_bad = n_bad + 1
      end do
      if (num_procs > 1) call MPI_ALLREDUCE(MPI_IN_PLACE, n_bad, 1, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, mpi_ierr)
      if (n_bad > 0) then
        if (.not. lo_done) call compute_flux_lo(mesh, sol, t, sum_lambda)
        call flux_balance(mesh, flux_lo, u_new)
        u_new = sol + dt*u_new
        call limit_flux(mesh, u_new, dt, mpi_send_recv, num_procs)
        call flux_balance(mesh, flux_ho, u_new)
        u_new = sol + dt*u_new
      end if
      time_flux = time_flux + MPI_WTIME() - t1
    end if

    do c = 1, mesh%n_elems
      if (mesh%elem(c)%is_ghost) cycle
      if (.not. admissible(u_new(:, c))) then
        print *, "ERROR: state not admissible, cell", c, mesh%elem(c)%coord, "u =", u_new(:, c), "t =", t
        error stop
      end if
    end do
    if (num_procs > 1) call mpi_memory_exchange(mpi_send_recv, mesh%n_elems, 5, u_new)
  end subroutine euler_step

  ! cell averages of a smooth exact solution
  subroutine exact_average(mesh, i, t, u)
    implicit none
    type(mesh_type), intent(in) :: mesh
    integer(kind=ENTIER), intent(in) :: i
    real(kind=DOUBLE), intent(in) :: t
    real(kind=DOUBLE), intent(out) :: u(5)
    integer(kind=ENTIER) :: q
    real(kind=DOUBLE) :: w(5)
    real(kind=DOUBLE), allocatable :: pts(:, :), wts(:)

    call cell_points(mesh, i, degree/2 + 4, pts, wts)
    u = 0.0_DOUBLE
    do q = 1, size(wts)
      call sol_exact(pts(:, q), t, w)
      u = u + wts(q)*primit_to_conserv(w)
    end do
    u = u/sum(wts)
  end subroutine exact_average

  subroutine init_sol(mesh, sol, mpi_send_recv, num_procs)
    use mpi
    implicit none
    type(mesh_type), intent(in) :: mesh
    real(kind=DOUBLE), intent(inout) :: sol(5, mesh%n_elems)
    type(mpi_send_recv_type), intent(inout) :: mpi_send_recv
    integer(kind=ENTIER), intent(in) :: num_procs
    integer(kind=ENTIER) :: i
    integer :: mpi_ierr
    real(kind=DOUBLE) :: rmin, vol, w(5)

    if (init_isentropic_vortex .or. init_wave .or. init_dmr) then
      do i = 1, mesh%n_elems
        call exact_average(mesh, i, 0.0_DOUBLE, sol(:, i))
      end do
    else if (init_1drp) then
      do i = 1, mesh%n_elems
        sol(:, i) = primit_to_conserv(merge(sol_w_1drp_l, sol_w_1drp_r, mesh%elem(i)%coord(1) < x1drp))
      end do
    else if (init_spherical) then
      do i = 1, mesh%n_elems
        sol(:, i) = primit_to_conserv(merge(sol_w_1drp_l, sol_w_1drp_r, norm2(mesh%elem(i)%coord) < r_spherical))
      end do
    else if (init_sedov) then   ! e_sedov shared by volume between the cells with |x| <= max(r_sedov, min|x|)
      rmin = huge(1.0_DOUBLE)
      do i = 1, mesh%n_elems
        if (.not. mesh%elem(i)%is_ghost) rmin = min(rmin, norm2(mesh%elem(i)%coord))
      end do
      call MPI_ALLREDUCE(MPI_IN_PLACE, rmin, 1, MPI_DOUBLE, MPI_MIN, MPI_COMM_WORLD, mpi_ierr)
      rmin = max(rmin, r_sedov) + 1e-14_DOUBLE
      vol = 0.0_DOUBLE
      do i = 1, mesh%n_elems
        if (.not. mesh%elem(i)%is_ghost .and. norm2(mesh%elem(i)%coord) <= rmin) vol = vol + mesh%elem(i)%volume
      end do
      call MPI_ALLREDUCE(MPI_IN_PLACE, vol, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD, mpi_ierr)
      do i = 1, mesh%n_elems
        w = (/1.0_DOUBLE, 0.0_DOUBLE, 0.0_DOUBLE, 0.0_DOUBLE, p_sedov/)
        sol(:, i) = primit_to_conserv(w)
        if (norm2(mesh%elem(i)%coord) <= rmin) sol(5, i) = e_sedov/vol
      end do
    else if (init_uniform) then
      do i = 1, mesh%n_elems
        sol(:, i) = primit_to_conserv(sol_uniform)
      end do
    else
      print *, "[-] No init chosen!"
      error stop
    end if
    if (num_procs > 1) call mpi_memory_exchange(mpi_send_recv, mesh%n_elems, 5, sol)
  end subroutine init_sol

  ! L1, L2 and Linf errors on the cell averages of rho, and where the largest one is
  subroutine compute_error(mesh, sol, t, me)
    use mpi
    implicit none
    type(mesh_type), intent(in) :: mesh
    real(kind=DOUBLE), intent(in) :: sol(5, mesh%n_elems), t
    integer(kind=ENTIER), intent(in) :: me
    integer(kind=ENTIER) :: i
    integer :: mpi_ierr
    real(kind=DOUBLE) :: e(4), u(5), em(1), x(3)

    em = 0.0_DOUBLE; x = 0.0_DOUBLE
    e = 0.0_DOUBLE
    do i = 1, mesh%n_elems
      if (mesh%elem(i)%is_ghost) cycle
      call exact_average(mesh, i, t, u)
      if (abs(sol(1, i) - u(1)) > em(1)) then
        em = abs(sol(1, i) - u(1)); x = mesh%elem(i)%coord
      end if
      e(1) = e(1) + mesh%elem(i)%volume*abs(sol(1, i) - u(1))
      e(2) = e(2) + mesh%elem(i)%volume*(sol(1, i) - u(1))**2
      e(3) = e(3) + mesh%elem(i)%volume
      e(4) = e(4) + 1.0_DOUBLE
    end do
    call MPI_ALLREDUCE(MPI_IN_PLACE, e, 4, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD, mpi_ierr)
    u(1) = em(1)
    call MPI_ALLREDUCE(MPI_IN_PLACE, em, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD, mpi_ierr)
    if (em(1) == u(1)) print '(a,es14.6,a,3f9.4)', " [error] Linf (rho) =", em, "  at", x
    if (me == 0) print '(a,es14.6,a,2es14.6)', " [error] h =", (e(3)/e(4))**(1.0_DOUBLE/ndim), &
      "  L1, L2 (rho) =", e(1)/e(3), sqrt(e(2)/e(3))
  end subroutine compute_error
end module fastweno_euler_module
