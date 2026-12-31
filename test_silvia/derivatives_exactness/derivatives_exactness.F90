! Exactness of the cell gradients and Hessians on a prism boundary layer (mesh_bl.py):
! silvia_derivatives_module against the aho chain used so far (ARD settings).
! Errors relative to the max of the exact derivative, per cell class: wall / other boundary / interior.
! usage: subfvsilviaderiv <mesh.msh> <wall radius> <layer thickness> [2d]
! 2d: one layer of hexahedra (mesh_bl.py ... 2d), boundary_2d and fields independent of z
! 5th argument 'defaut': aho chain with its default settings (eps_weight_num = 1e-2, weno_power = 1)
program derivatives_exactness
  use mpi
  use precision_module
  use mpi_module
  use mesh_module
  use mesh_reading_module
  use mesh_connectivity_module
  use mesh_geometry_module
  use quadrature_module, only: volume_quad_pts
  use silvia_derivatives_module
  use silvia_cweno_module
  use arbitrary_high_order_module, only: compute_next_order_derivative, use_green_gauss, eps_weight_h, &
    weno_power, oi_cell_variation, hess_oi_from_grad, oi_ref2
  implicit none

  integer(kind=ENTIER), parameter :: nv = 4
  character(len=12), parameter :: fname(nv) = (/'linear      ', 'quadratic   ', 'cubic       ', 'layer exp   '/)
  type(mesh_type) :: mesh
  type(mpi_send_recv_type) :: msr
  integer(kind=ENTIER) :: me, np, c, k, n, i, e
  integer :: ierr
  character(len=255) :: path, file, arg, bc(2)
  real(kind=DOUBLE) :: rw, thick, x0(3), xs(3), f, df(3), hf(3, 3)
  logical :: b2d
  real(kind=DOUBLE), allocatable :: u(:, :), sc(:, :), ge(:, :, :), he(:, :, :, :)
  real(kind=DOUBLE), allocatable :: g(:, :, :), gv(:, :, :), h(:, :, :, :), hv(:, :, :, :)
  real(kind=DOUBLE), allocatable :: gf(:, :), hfl(:, :), x(:, :), pts(:, :), wts(:)
  integer(kind=ENTIER), allocatable :: cls(:), acl(:)
  real(kind=DOUBLE), allocatable :: mom(:, :, :), g2(:, :, :)
  real(kind=DOUBLE), allocatable :: ub(:, :)
  logical, allocatable :: bcl(:)
  integer(kind=ENTIER) :: sf, fc

  call MPI_INIT(ierr)
  call MPI_COMM_SIZE(MPI_COMM_WORLD, np, ierr)
  call MPI_COMM_RANK(MPI_COMM_WORLD, me, ierr)
  call get_command_argument(1, file)
  call get_command_argument(2, arg); read(arg, *) rw
  call get_command_argument(3, arg); read(arg, *) thick
  call get_command_argument(4, arg); b2d = arg == '2d'
  path = './'; bc(1) = 'wall_surf'; bc(2) = 'side_surf'
  call read_mesh_msh(mesh, path, file, 2_ENTIER, bc, me, np, msr)
  call build_mesh(mesh, np, msr, .true., b2d)
  call compute_geometry_mesh(mesh, .true., b2d, me, np)

  ! cell classes: 1 touches the wall, 2 touches another boundary, 3 interior
  allocate(cls(mesh%n_elems)); cls = 3
  do c = 1, mesh%n_elems
    do k = 1, mesh%elem(c)%n_vert
      i = mesh%elem(c)%vert(k)
      if (.not. mesh%vert(i)%is_bound) cycle
      if (abs(radius(mesh%vert(i)%coord) - rw) < 1.0e-9_DOUBLE*rw) then
        cls(c) = min(cls(c), 1_ENTIER)
      else
        cls(c) = 2
      end if
    end do
  end do

  ! cell averages (degree-3 rule) and exact derivatives at the centroids
  call reset_x0()
  allocate(u(nv, mesh%n_elems), sc(nv, mesh%n_elems), ge(nv, 3, mesh%n_elems), he(nv, 3, 3, mesh%n_elems))
  sc = 1.0_DOUBLE
  do c = 1, mesh%n_elems
    n = mesh%elem(c)%n_vert
    allocate(x(3, n))
    do k = 1, n
      x(:, k) = mesh%vert(mesh%elem(c)%vert(k))%coord
    end do
    call volume_quad_pts(n, x, 3_ENTIER, pts, wts)
    if (.not. allocated(mom)) allocate(mom(3, 3, mesh%n_elems))
    mom(:, :, c) = 0.0_DOUBLE
    do k = 1, size(wts)
      do i = 1, 3
        mom(:, i, c) = mom(:, i, c) + wts(k)*(pts(:, k) - mesh%elem(c)%coord)*(pts(i, k) - mesh%elem(c)%coord(i))
      end do
    end do
    mom(:, :, c) = mom(:, :, c)/sum(wts)
    do i = 1, nv
      u(i, c) = 0.0_DOUBLE
      do k = 1, size(wts)
        call field(i, pts(:, k), f, df, hf)
        u(i, c) = u(i, c) + wts(k)*f
      end do
      u(i, c) = u(i, c)/sum(wts)
      call field(i, mesh%elem(c)%coord, f, ge(i, :, c), he(i, :, :, c))
    end do
    deallocate(x, pts, wts)
  end do

  ! aspect classes: 1 below 3, 2 from 3 to 30, 3 above 30 (max/min centroid-to-face distance, in-plane faces)
  allocate(acl(mesh%n_elems))
  do c = 1, mesh%n_elems
    acl(c) = 1
    if (aspect(c) > 3.0_DOUBLE) acl(c) = 2
    if (aspect(c) > 30.0_DOUBLE) acl(c) = 3
  end do
  print '(a, 3i8)', ' cells by aspect ratio (<3 / 3-30 / >30):', (count(acl == k), k = 1, 3)

  allocate(g2(nv, 3, mesh%n_elems))
  allocate(g(nv, 3, mesh%n_elems), gv(nv, 3, mesh%n_vert), h(nv, 3, 3, mesh%n_elems), hv(nv, 3, 3, mesh%n_vert))
  ! boundary states: exact point values at the sub-face centres, on the non-wall boundaries
  allocate(ub(nv, mesh%n_sub_faces), bcl(mesh%n_sub_faces)); ub = 0.0_DOUBLE; bcl = .false.
  do sf = 1, mesh%n_sub_faces
    fc = mesh%sub_face(sf)%mesh_face
    if (mesh%face(fc)%right_neigh > 0) cycle
    if (b2d .and. abs(mesh%sub_face(sf)%norm(3)) > 0.5_DOUBLE) cycle
    if (all((/(abs(radius(mesh%vert(mesh%face(fc)%vert(k))%coord) - rw) < 1.0e-9_DOUBLE*rw, &
      k = 1, mesh%face(fc)%n_vert)/))) cycle
    bcl(sf) = .true.
    xs = 0.5_DOUBLE*(mesh%vert(mesh%sub_face(sf)%mesh_vert)%coord + mesh%face(fc)%coord)
    do i = 1, nv
      call field(i, xs, ub(i, sf), df, hf)
    end do
  end do
  print '(a, 3i8)', ' cells (wall / other boundary / interior):', (count(cls == k), k = 1, 3)
  call setup_derivatives(mesh, b2d, int(np), msr, bcl)
  print '(/, a, i8)', ' closed boundaries: vertices with singular Hessian correction:', n_vert_r_singular
  do e = 1, 3
    der_eps = merge(1.0e8_DOUBLE, 1.0e-3_DOUBLE, e == 1); der_m6 = e == 3
    arg = merge('linear weights  ', 'der_eps = 1e-3  ', e == 1)
    if (e == 3) arg = 'm6 weights'
    call compute_derivatives(mesh, int(np), msr, nv, u, sc, ub, g2, gv)
    call compute_derivatives(mesh, int(np), msr, nv, u, sc, ub, g, gv, h, hv)
    call report('new, '//trim(arg))
    call recon('reconstruction at the sub-faces, '//trim(arg))
  end do
  der_m6 = .false.
  call cweno_test()
  call get_environment_variable('CWENO_ONLY', arg)
  if (arg /= '') then
    call MPI_FINALIZE(ierr); stop
  end if
  call noise_gain()
  call smooth_test()

  ! aho chain as in aho_reconstruction (ARD SILVIA_PARAM)
  use_green_gauss = .true.
  call get_command_argument(5, arg)
  if (arg /= 'defaut') then
    eps_weight_h = 5.0e-4_DOUBLE; weno_power = 2
    oi_cell_variation = .true.; hess_oi_from_grad = .true.
    allocate(oi_ref2(nv, mesh%n_elems)); oi_ref2 = sc
  end if
  allocate(gf(3*nv, mesh%n_elems), hfl(9*nv, mesh%n_elems))
  call compute_next_order_derivative(mesh, 3_ENTIER, nv, b2d, u, gf, deriv_order=1_ENTIER)
  call compute_next_order_derivative(mesh, 3_ENTIER, 3*nv, b2d, gf, hfl, deriv_order=2_ENTIER)
  do c = 1, mesh%n_elems
    do e = 1, 3
      g(:, e, c) = gf((e - 1)*nv + 1:e*nv, c)
      do k = 1, 3
        h(:, k, e, c) = hfl((e - 1)*3*nv + (k - 1)*nv + 1:(e - 1)*3*nv + k*nv, c)
      end do
    end do
    do i = 1, nv
      h(i, :, :, c) = 0.5_DOUBLE*(h(i, :, :, c) + transpose(h(i, :, :, c)))
    end do
  end do
  call report('aho chain ('//trim(merge('defaut', 'ARD   ', arg == 'defaut'))//')')

  call MPI_FINALIZE(ierr)

contains

  ! origin of the test fields (field() reads x0)
  subroutine reset_x0()
    integer(kind=ENTIER) :: cc
    x0 = 0.0_DOUBLE
    do cc = 1, mesh%n_elems
      x0 = x0 + mesh%elem(cc)%coord/mesh%n_elems
    end do
    if (b2d) x0(3) = 0.0_DOUBLE
  end subroutine reset_x0

  ! distance to the wall axis (2d) or centre (3d)
  real(kind=DOUBLE) function radius(xp)
    real(kind=DOUBLE), intent(in) :: xp(3)
    radius = norm2(xp)
    if (b2d) radius = norm2(xp(1:2))
  end function radius

  ! 1 linear, 2 quadratic, 3 cubic in y = (x - x0)/thick ; 4 exp(-s/delta)(1 + 0.2 y3 (y1 in 2d)), s wall distance
  ! 2d: z set to 0 and its derivatives dropped
  subroutine field(i, xp, f, df, hf)
    integer(kind=ENTIER), intent(in) :: i
    real(kind=DOUBLE), intent(in) :: xp(3)
    real(kind=DOUBLE), intent(out) :: f, df(3), hf(3, 3)
    real(kind=DOUBLE) :: xq(3), y(3), r, s, dl, ex, tz, ds(3), hs(3, 3), dt(3)
    integer(kind=ENTIER) :: a
    xq = xp
    if (b2d) xq(3) = 0.0_DOUBLE
    y = (xq - x0)/thick
    df = 0.0_DOUBLE; hf = 0.0_DOUBLE
    select case (i)
    case (1)
      f = 1.0_DOUBLE + y(1) + 2.0_DOUBLE*y(2) - y(3)
      df = (/1.0_DOUBLE, 2.0_DOUBLE, -1.0_DOUBLE/)
    case (2, 3)
      f = y(1)**2 + 0.5_DOUBLE*y(2)**2 - y(1)*y(3) + 0.7_DOUBLE*y(2)*y(3) + y(1)
      df = (/2.0_DOUBLE*y(1) - y(3) + 1.0_DOUBLE, y(2) + 0.7_DOUBLE*y(3), -y(1) + 0.7_DOUBLE*y(2)/)
      hf(1, :) = (/2.0_DOUBLE, 0.0_DOUBLE, -1.0_DOUBLE/)
      hf(2, :) = (/0.0_DOUBLE, 1.0_DOUBLE, 0.7_DOUBLE/)
      hf(3, :) = (/-1.0_DOUBLE, 0.7_DOUBLE, 0.0_DOUBLE/)
      if (i == 3) then
        f = f + y(1)**3 - y(1)*y(2)*y(3) + 0.5_DOUBLE*y(3)**3
        df = df + (/3.0_DOUBLE*y(1)**2 - y(2)*y(3), -y(1)*y(3), -y(1)*y(2) + 1.5_DOUBLE*y(3)**2/)
        hf(1, :) = hf(1, :) + (/6.0_DOUBLE*y(1), -y(3), -y(2)/)
        hf(2, :) = hf(2, :) + (/-y(3), 0.0_DOUBLE, -y(1)/)
        hf(3, :) = hf(3, :) + (/-y(2), -y(1), 3.0_DOUBLE*y(3)/)
      end if
    case default
      r = norm2(xq); s = r - rw; dl = 0.2_DOUBLE*thick
      a = merge(1_ENTIER, 3_ENTIER, b2d)
      ex = exp(-s/dl); tz = 1.0_DOUBLE + 0.2_DOUBLE*y(a)
      ds = xq/r; dt = 0.0_DOUBLE; dt(a) = 0.2_DOUBLE
      do a = 1, 3
        hs(:, a) = -ds*ds(a)/r
        hs(a, a) = hs(a, a) + 1.0_DOUBLE/r
      end do
      f = ex*tz
      df = (-ex/dl*ds*tz + ex*dt/thick)*thick
      do a = 1, 3
        hf(:, a) = (ex/dl**2*ds*ds(a)*tz - ex/dl*hs(:, a)*tz - ex/dl*(ds*dt(a) + dt*ds(a))/thick)*thick**2
      end do
    end select
    df = df/thick; hf = hf/thick**2
    if (b2d) then
      df(3) = 0.0_DOUBLE; hf(3, :) = 0.0_DOUBLE; hf(:, 3) = 0.0_DOUBLE
    end if
  end subroutine field

  ! sqrt(max/min eigenvalue) of the cell second moments (in-plane block in 2d)
  real(kind=DOUBLE) function aspect(cc)
    integer(kind=ENTIER), intent(in) :: cc
    real(kind=DOUBLE) :: m(3, 3), lam(3), wk(20)
    integer :: nn, info
    nn = merge(2, 3, b2d)
    m = mom(:, :, cc)
    call dsyev('N', 'U', nn, m, 3, lam, wk, 20, info)
    aspect = sqrt(lam(nn)/max(lam(1), tiny(1.0_DOUBLE)))
  end function aspect

  ! CWENO P2: the four fields shifted by 10 (positive eps scales), linear weights then cw_weight_power = 4
  subroutine cweno_test()
    real(kind=DOUBLE), allocatable :: u5(:, :), g5(:, :, :), h5(:, :, :, :)
    integer(kind=ENTIER) :: pw
    call setup_cweno(mesh, b2d, mom, int(np), msr)
    allocate(u5(5, mesh%n_elems), g5(5, 3, mesh%n_elems), h5(5, 3, 3, mesh%n_elems))
    u5(1:4, :) = 10.0_DOUBLE + u; u5(5, :) = 10.0_DOUBLE + u(1, :)
    do pw = 0, 4, 4
      cw_weight_power = pw
      call cweno_derivatives(mesh, u5, g5, h5, int(np), msr)
      g = g5(1:4, :, :); h = h5(1:4, :, :, :)
      if (pw == 0) then
        block
          integer(kind=ENTIER) :: cw, cc
          real(kind=DOUBLE) :: em, ec
          em = 0.0_DOUBLE; cw = 0
          do cc = 1, mesh%n_elems
            if (mesh%elem(cc)%is_ghost .or. cls(cc) /= 3) cycle
            ec = norm2(h(3, :, :, cc) - he(3, :, :, cc))
            if (ec > em) then
              em = ec; cw = cc
            end if
          end do
          print '(a, i8, a, 3es12.4, a, es10.3, a, i4, a, f8.1)', ' worst cubic H: cell', cw, ' x', mesh%elem(cw)%coord, &
            ' r-R', norm2(mesh%elem(cw)%coord) - rw, ' ring', mesh%elem(cw)%n_neigh_by_vert, ' aspect', aspect(cw)
          print '(a, 9es11.3)', '   exact ', he(3, :, :, cw)
          print '(a, 9es11.3)', '   cweno ', h(3, :, :, cw)
          print '(a, 9es11.3)', '   gradient exact/cweno ', ge(3, :, cw), g(3, :, cw)
        end block
      end if
      call report('CWENO P2, cw_weight_power = '//achar(48 + pw))
      call recon('CWENO P2 reconstruction at the sub-faces, cw_weight_power = '//achar(48 + pw))
      print '(a, 3f8.4)', ' central weight / lam0 (min over variables): min, mean, fraction < 0.5 :', &
        minval(cw_central_weight, mask=.not. mesh%elem(:)%is_ghost), sum(cw_central_weight, mask=.not. mesh%elem(:)%is_ghost) &
        /count(.not. mesh%elem(:)%is_ghost), real(count(cw_central_weight < 0.5_DOUBLE .and. .not. mesh%elem(:)%is_ghost), DOUBLE) &
        /count(.not. mesh%elem(:)%is_ghost)
    end do
    cw_weight_power = 4
  end subroutine cweno_test

  ! errors at the sub-face centres of u_c (o1), u_c + g2.d (o2, no Hessian), silvia o3 polynomial (g, h),
  ! o2 and o3 relative to o1, rms and max per aspect class
  subroutine recon(title)
    character(len=*), intent(in) :: title
    real(kind=DOUBLE) :: d(3), xq(3), fe, e1, e2, e3, r(3, 3), m2(3), m3(3)
    integer(kind=ENTIER) :: cc, i, kk, s1, a, b, nq(3)
    print '(/, a)', ' == '//trim(title)
    print '(a)', ' field          o2/o1 rms (AR <3 / 3-30 / >30)        o3/o1 rms                    o3/o1 max'
    do i = 1, nv
      r = 0.0_DOUBLE; nq = 0; m2 = 0.0_DOUBLE; m3 = 0.0_DOUBLE
      do cc = 1, mesh%n_elems
        if (mesh%elem(cc)%is_ghost) cycle
        do kk = 1, mesh%elem(cc)%n_sub_faces
          s1 = mesh%elem(cc)%sub_face(kk)
          if (b2d .and. abs(mesh%sub_face(s1)%norm(3)) > 0.5_DOUBLE) cycle
          xq = 0.5_DOUBLE*(mesh%vert(mesh%sub_face(s1)%mesh_vert)%coord + mesh%face(mesh%sub_face(s1)%mesh_face)%coord)
          call field(i, xq, fe, df, hf)
          d = xq - mesh%elem(cc)%coord
          e1 = u(i, cc) - fe
          e2 = e1 + dot_product(g2(i, :, cc), d)
          e3 = e1 + dot_product(g(i, :, cc), d)
          do b = 1, 3
            do a = 1, 3
              e3 = e3 + 0.5_DOUBLE*h(i, a, b, cc)*(d(a)*d(b) - mom(a, b, cc))
            end do
          end do
          a = acl(cc); nq(a) = nq(a) + 1
          r(1, a) = r(1, a) + e1**2; r(2, a) = r(2, a) + e2**2; r(3, a) = r(3, a) + e3**2
          m2(a) = max(m2(a), abs(e1)); m3(a) = max(m3(a), abs(e3))
        end do
      end do
      do a = 1, 3
        if (r(1, a) > 0.0_DOUBLE) then
          r(2, a) = sqrt(r(2, a)/r(1, a)); r(3, a) = sqrt(r(3, a)/r(1, a)); m3(a) = m3(a)/m2(a)
        else
          r(2:3, a) = 0.0_DOUBLE; m3(a) = 0.0_DOUBLE
        end if
      end do
      print '(1x, a12, 3es10.2, 2x, 3es10.2, 2x, 3es10.2)', fname(i), r(2, :), r(3, :), m3
    end do
  end subroutine recon

  ! random cell averages (zero boundary states): rms over the sub-faces of the reconstructed excursion
  ! g2.d (o2) and o3 polynomial minus u_c, divided by the rms cell value, per aspect class
  subroutine noise_gain()
    real(kind=DOUBLE) :: un(1, mesh%n_elems), s1(1, mesh%n_elems), ubn(1, mesh%n_sub_faces)
    real(kind=DOUBLE) :: gn2(1, 3, mesh%n_elems), gn(1, 3, mesh%n_elems), gvn(1, 3, mesh%n_vert)
    real(kind=DOUBLE) :: hn(1, 3, 3, mesh%n_elems), hvn(1, 3, 3, mesh%n_vert)
    real(kind=DOUBLE) :: d(3), xq(3), e2, e3, r(3, 3)
    integer(kind=ENTIER) :: cc, kk, sq, a, b, ee
    call random_number(un); un = un - 0.5_DOUBLE; s1 = 1.0_DOUBLE; ubn = 0.0_DOUBLE
    print '(/, a)', ' == noise gain: rms reconstructed excursion / rms cell noise'
    print '(a)', ' weights            o2 (AR <3 / 3-30 / >30)        o3 (AR <3 / 3-30 / >30)'
    do ee = 1, 3
      der_eps = merge(1.0e8_DOUBLE, 1.0e-3_DOUBLE, ee == 1); der_m6 = ee == 3
      call compute_derivatives(mesh, int(np), msr, 1_ENTIER, un, s1, ubn, gn2, gvn)
      call compute_derivatives(mesh, int(np), msr, 1_ENTIER, un, s1, ubn, gn, gvn, hn, hvn)
      r = 0.0_DOUBLE
      do cc = 1, mesh%n_elems
        if (mesh%elem(cc)%is_ghost) cycle
        do kk = 1, mesh%elem(cc)%n_sub_faces
          sq = mesh%elem(cc)%sub_face(kk)
          if (b2d .and. abs(mesh%sub_face(sq)%norm(3)) > 0.5_DOUBLE) cycle
          xq = 0.5_DOUBLE*(mesh%vert(mesh%sub_face(sq)%mesh_vert)%coord + mesh%face(mesh%sub_face(sq)%mesh_face)%coord)
          d = xq - mesh%elem(cc)%coord
          e2 = dot_product(gn2(1, :, cc), d); e3 = dot_product(gn(1, :, cc), d)
          do b = 1, 3
            do a = 1, 3
              e3 = e3 + 0.5_DOUBLE*hn(1, a, b, cc)*(d(a)*d(b) - mom(a, b, cc))
            end do
          end do
          a = acl(cc)
          r(1, a) = r(1, a) + un(1, cc)**2; r(2, a) = r(2, a) + e2**2; r(3, a) = r(3, a) + e3**2
        end do
      end do
      do a = 1, 3
        if (r(1, a) > 0.0_DOUBLE) r(2:3, a) = sqrt(r(2:3, a)/r(1, a))
      end do
      print '(1x, a16, 3es10.2, 2x, 3es10.2)', merge('linear          ', 'der_eps = 1e-3  ', ee == 1)//'', r(2, :), r(3, :)
    end do
    der_m6 = .false.
  end subroutine noise_gain

  ! fields 3, 4 + cell noise q |H_exact| tr(M) (uniform, zero mean), m6 weights ; Hessian smoothed by
  ! k rolling vertex-neighbour volume averages ; rms o3 sub-face error / o1, and Hessian rms error / |H|
  subroutine smooth_test()
    real(kind=DOUBLE) :: un(nv, mesh%n_elems), hs(nv, 3, 3, mesh%n_elems), hn(nv, 3, 3, mesh%n_elems)
    real(kind=DOUBLE) :: rn(mesh%n_elems), d(3), xq(3), fe, e1, e2, e3, r(4, 3), eh(2, 3), q, vs, hm(3, 3)
    integer(kind=ENTIER) :: cc, kk, s1, a, b, i, iq, kp, p, j, nb, st(400), ns
    call random_number(rn); rn = 2.0_DOUBLE*rn - 1.0_DOUBLE
    der_eps = 1.0e-3_DOUBLE; der_m6 = .true.
    print '(/, a)', ' == noisy fields (noise q x quadratic content sqrt(tr(HMHM)/2)), Hessian smoothed by k vertex-neighbour averages'
    print '(a)', ' error of the reconstructed variation (poly - u_c vs f - ubar), rms / rms(f - ubar), and H err rms / |H|'
    print '(a)', ' field        q    k   o2 (AR <3 / 3-30 / >30)           o3                            H err'
    do i = 3, nv
      do iq = 1, 3
        q = merge(0.0_DOUBLE, merge(0.3_DOUBLE, 1.0_DOUBLE, iq == 2), iq == 1)
        un = u
        do cc = 1, mesh%n_elems
          hm = matmul(he(i, :, :, cc), mom(:, :, cc))
          un(i, cc) = u(i, cc) + q*rn(cc)*sqrt(0.5_DOUBLE*sum(hm*transpose(hm)))
        end do
        call compute_derivatives(mesh, int(np), msr, nv, un, sc, ub, g2, gv)
        call compute_derivatives(mesh, int(np), msr, nv, un, sc, ub, g, gv, h, hv)
        hs = h
        do kp = 0, 4
          if (kp > 0) then
            do cc = 1, mesh%n_elems
              ns = 0; hn(:, :, :, cc) = mesh%elem(cc)%volume*hs(:, :, :, cc); vs = mesh%elem(cc)%volume
              do kk = 1, mesh%elem(cc)%n_vert
                j = mesh%elem(cc)%vert(kk)
                do a = 1, mesh%vert(j)%n_elems_neigh
                  nb = mesh%vert(j)%elem_neigh(a)
                  if (nb == cc .or. any(st(1:ns) == nb)) cycle
                  ns = ns + 1; st(ns) = nb
                  hn(:, :, :, cc) = hn(:, :, :, cc) + mesh%elem(nb)%volume*hs(:, :, :, nb); vs = vs + mesh%elem(nb)%volume
                end do
              end do
              hn(:, :, :, cc) = hn(:, :, :, cc)/vs
            end do
            hs = hn
          end if
          if (kp == 3) cycle
          r = 0.0_DOUBLE; eh = 0.0_DOUBLE
          do cc = 1, mesh%n_elems
            if (mesh%elem(cc)%is_ghost) cycle
            a = acl(cc)
            eh(1, a) = eh(1, a) + sum((hs(i, :, :, cc) - he(i, :, :, cc))**2); eh(2, a) = eh(2, a) + sum(he(i, :, :, cc)**2)
            do kk = 1, mesh%elem(cc)%n_sub_faces
              s1 = mesh%elem(cc)%sub_face(kk)
              if (b2d .and. abs(mesh%sub_face(s1)%norm(3)) > 0.5_DOUBLE) cycle
              xq = 0.5_DOUBLE*(mesh%vert(mesh%sub_face(s1)%mesh_vert)%coord + mesh%face(mesh%sub_face(s1)%mesh_face)%coord)
              call field(i, xq, fe, df, hf)
              d = xq - mesh%elem(cc)%coord
              e1 = fe - u(i, cc)
              e2 = dot_product(g2(i, :, cc), d) - e1
              e3 = dot_product(g(i, :, cc), d) - e1
              do b = 1, 3
                do p = 1, 3
                  e3 = e3 + 0.5_DOUBLE*hs(i, p, b, cc)*(d(p)*d(b) - mom(p, b, cc))
                end do
              end do
              r(1, a) = r(1, a) + e1**2; r(2, a) = r(2, a) + e2**2; r(3, a) = r(3, a) + e3**2
            end do
          end do
          do a = 1, 3
            if (r(1, a) > 0.0_DOUBLE) r(2:3, a) = sqrt(r(2:3, a)/r(1, a))
            if (eh(2, a) > 0.0_DOUBLE) eh(1, a) = sqrt(eh(1, a)/eh(2, a))
          end do
          print '(1x, a12, f4.1, i4, 3es10.2, 2x, 3es10.2, 2x, 3es10.2)', fname(i), q, kp, r(2, :), r(3, :), eh(1, :)
        end do
      end do
    end do
    ! pure cell noise: rms excursion of o3 at the sub-faces / rms noise, per k
    print '(a)', ' pure noise, o3 gain (AR <3 / 3-30 / >30) for k = 0, 1, 2, 4'
    un = 0.0_DOUBLE; un(nv, :) = rn
    call compute_derivatives(mesh, int(np), msr, nv, un, sc, 0.0_DOUBLE*ub, g, gv, h, hv)
    hs = h
    do kp = 0, 4
      if (kp > 0) then
        do cc = 1, mesh%n_elems
          ns = 0; hn(:, :, :, cc) = mesh%elem(cc)%volume*hs(:, :, :, cc); vs = mesh%elem(cc)%volume
          do kk = 1, mesh%elem(cc)%n_vert
            j = mesh%elem(cc)%vert(kk)
            do a = 1, mesh%vert(j)%n_elems_neigh
              nb = mesh%vert(j)%elem_neigh(a)
              if (nb == cc .or. any(st(1:ns) == nb)) cycle
              ns = ns + 1; st(ns) = nb
              hn(:, :, :, cc) = hn(:, :, :, cc) + mesh%elem(nb)%volume*hs(:, :, :, nb); vs = vs + mesh%elem(nb)%volume
            end do
          end do
          hn(:, :, :, cc) = hn(:, :, :, cc)/vs
        end do
        hs = hn
      end if
      if (kp == 3) cycle
      r = 0.0_DOUBLE
      do cc = 1, mesh%n_elems
        if (mesh%elem(cc)%is_ghost) cycle
        a = acl(cc)
        do kk = 1, mesh%elem(cc)%n_sub_faces
          s1 = mesh%elem(cc)%sub_face(kk)
          if (b2d .and. abs(mesh%sub_face(s1)%norm(3)) > 0.5_DOUBLE) cycle
          xq = 0.5_DOUBLE*(mesh%vert(mesh%sub_face(s1)%mesh_vert)%coord + mesh%face(mesh%sub_face(s1)%mesh_face)%coord)
          d = xq - mesh%elem(cc)%coord
          e3 = dot_product(g(nv, :, cc), d); e2 = 0.0_DOUBLE
          do b = 1, 3
            do p = 1, 3
              e2 = e2 + 0.5_DOUBLE*hs(nv, p, b, cc)*(d(p)*d(b) - mom(p, b, cc))
            end do
          end do
          r(1, a) = r(1, a) + rn(cc)**2; r(2, a) = r(2, a) + (e3 + e2)**2; r(3, a) = r(3, a) + e2**2
        end do
      end do
      do a = 1, 3
        if (r(1, a) > 0.0_DOUBLE) r(2:3, a) = sqrt(r(2:3, a)/r(1, a))
      end do
      print '(1x, a12, 4x, i4, 3es10.2, a, 3es10.2)', 'o3 gain', kp, r(2, :), '   quadratic part', r(3, :)
    end do
    der_m6 = .false.
  end subroutine smooth_test

  subroutine report(title)
    character(len=*), intent(in) :: title
    real(kind=DOUBLE) :: gref, href, eg, eh, mg(3), mh(3), rg(3), rh(3)
    integer(kind=ENTIER) :: nc(3), cc, i, k
    print '(/, a)', ' == '//title
    print '(a)', ' field          grad err max (wall / bnd / int)    rms int  |  hess err max (wall / bnd / int)    rms int'
    do i = 1, nv
      gref = 0.0_DOUBLE; href = 0.0_DOUBLE
      do cc = 1, mesh%n_elems
        gref = max(gref, norm2(ge(i, :, cc))); href = max(href, norm2(he(i, :, :, cc)))
      end do
      mg = 0.0_DOUBLE; mh = 0.0_DOUBLE; rg = 0.0_DOUBLE; rh = 0.0_DOUBLE; nc = 0
      do cc = 1, mesh%n_elems
        if (mesh%elem(cc)%is_ghost) cycle
        eg = norm2(g(i, :, cc) - ge(i, :, cc))/max(gref, tiny(1.0_DOUBLE))
        eh = norm2(h(i, :, :, cc) - he(i, :, :, cc))/max(href, tiny(1.0_DOUBLE))
        k = cls(cc); nc(k) = nc(k) + 1
        mg(k) = max(mg(k), eg); mh(k) = max(mh(k), eh)
        rg(k) = rg(k) + eg**2; rh(k) = rh(k) + eh**2
      end do
      rg = sqrt(rg/max(nc, 1)); rh = sqrt(rh/max(nc, 1))
      if (href == 0.0_DOUBLE) mh = 0.0_DOUBLE
      if (href == 0.0_DOUBLE) rh = 0.0_DOUBLE
      print '(1x, a12, 3es10.2, es11.2, "  |", 3es10.2, es11.2)', fname(i), mg, rg(3), mh, rh(3)
    end do
  end subroutine report
end program derivatives_exactness
