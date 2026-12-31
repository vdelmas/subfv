module silvia_base_module
  use precision_module
  use mesh_module
  use quadrature_module
  use mpi_module
  use arbitrary_high_order_module, only: compute_next_order_derivative, &
    aho_use_green_gauss => use_green_gauss, aho_gg_boundary_ls => gg_boundary_ls, &
    aho_eps_weight_h => eps_weight_h, aho_hess_oi_from_grad => hess_oi_from_grad, vertex_weno_weight, oi_ref2, weno_power
  use silvia_derivatives_module, only: setup_derivatives, compute_derivatives
  use silvia_cweno_module, only: setup_cweno, cweno_derivatives, cell_polys_at_vertices
  implicit none
  
  integer, parameter :: mnbc = 10 !Maximum number of boundaries
  real(kind=DOUBLE), parameter :: PI = 4.0_DOUBLE * datan(1.0_DOUBLE)

  !Default values
  real(kind=DOUBLE), parameter :: gamma = 1.4_DOUBLE 
  real(kind=DOUBLE), parameter :: Prandtl = 0.71_DOUBLE !Used to deduce kappa
  real(kind=DOUBLE) :: Cv_p = 720.19471_DOUBLE

  !If use_sutherland == FALSE, the given mu_p is used,
  !otherwise mu_p is found through sutherland's law 
  !with the reference state given by mu0, T0
  real(kind=DOUBLE) :: mu_p = 1.329e-5_DOUBLE
  logical :: use_sutherland = .FALSE.
  real(kind=DOUBLE) :: mu0 = 1.716e-5_DOUBLE
  real(kind=DOUBLE) :: T0 = 273.15_DOUBLE
  real(kind=DOUBLE), parameter :: C0 = 110.4_DOUBLE

  !Timestep
  real(kind=DOUBLE) :: cfl=1e5
  real(kind=DOUBLE) :: tmax=1.0, t, dt

  !Mesh
  character(len=255) :: meshfile_path, meshfile
  logical :: rescale = .false.
  logical :: periodic_mesh = .FALSE.
  real(kind=DOUBLE) :: rescale_factor=1.0_QUAD

  !Cylinder mapping of the original mesh
  logical :: use_cylinder_map = .FALSE.
  integer(kind=ENTIER) :: dim_cylinder_map = 2

  !Boundary conditions
  integer(kind=ENTIER) :: n_bc = 0
  character(len=255), dimension(mnbc) :: bc_name
  ! bc_val for Euler (rho, u, v, w, p)
  character(len=255), dimension(mnbc) :: bc_type = ""
  real(kind=DOUBLE), dimension(5, mnbc) :: bc_val
  ! bc_val_V for Viscous (u, v, w)
  character(len=255), dimension(mnbc) :: bc_type_V = ""
  real(kind=DOUBLE), dimension(3, mnbc) :: bc_val_V
  ! bc_val_T for Heat (T)
  character(len=255), dimension(mnbc) :: bc_type_T = ""
  real(kind=DOUBLE), dimension(mnbc) :: bc_val_T

  ! Precomputed BC type IDs — filled by init_flags after reading input
  integer, parameter :: BC_V_NEUMANN              = 1  ! "neumann" or ""
  integer, parameter :: BC_V_DIRICHLET            = 2  ! "dirichlet"
  integer, parameter :: BC_T_NEUMANN              = 1  ! "neumann" or ""
  integer, parameter :: BC_T_DIRICHLET            = 2  ! "dirichlet"
  integer, parameter :: BC_EULER_WALL              = 1  ! "wall" or ""
  integer, parameter :: BC_EULER_ADHERENCE_WALL    = 2  ! "adherence_wall"
  integer, parameter :: BC_EULER_FREESTREAM        = 3  ! "freestream"
  integer, parameter :: BC_EULER_OUTFLOWSUPERSONIC = 4  ! "outflowsupersonic"
  integer, parameter :: BC_EULER_INFLOW_POND            = 5  ! "inflow_pond"
  integer, parameter :: BC_EULER_INOUT_DOUBLE_MACH     = 6  ! "inout_double_mach"
  integer, parameter :: BC_EULER_DOUBLE_MACH_BOTTOM    = 7  ! "double_mach_bottom"
  integer, parameter :: BC_EULER_POTENTIAL_FLOW_2D    = 8  ! "potential_flow_2d"
  integer, parameter :: BC_EULER_POTENTIAL_FLOW_3D    = 9  ! "potential_flow_3d"
  integer, dimension(:), allocatable :: bc_V_id
  integer, dimension(:), allocatable :: bc_T_id
  integer, dimension(:), allocatable :: bc_euler_id

  integer(kind=ENTIER), dimension(mnbc) :: bc_type_id = BC_EULER_WALL
  ! Scheme integer IDs
  integer, parameter :: SCHEME_MULTI_POINT          = 1  ! "multi_point"
  integer, parameter :: SCHEME_MULTI_POINT_ISO      = 2  ! "multi_point_iso"
  integer, parameter :: SCHEME_THREE_WAVE           = 3  ! "three_wave"
  integer, parameter :: SCHEME_TWO_WAVE             = 4  ! "two_wave"
  integer, parameter :: SCHEME_MODIFIED_THREE_WAVE  = 5  ! "modified_three_wave"
  integer, parameter :: SCHEME_MULTI_POINT_PRESSURE    = 6  ! "multi_point_pressure"
  integer, parameter :: SCHEME_MULTI_POINT_PRESSURE_PH = 8  ! "multi_point_pressure_ph"
  integer, parameter :: SCHEME_WIP                     = 7  ! "WIP"
  integer, parameter :: SCHEME_USI3D                   = 9  ! "USI3D"
  integer, parameter :: SCHEME_MULTI_POINT_VILAR       = 10 ! "multi_point_vilar"
  integer, parameter :: SCHEME_ZB                   = 42 ! "ZB_*_*"
  integer, parameter :: N_QP_SUBFACE_SIMPSON = 9
  integer, parameter :: SUBFACE_QUAD_SIMPSON = 1
  integer, parameter :: SUBFACE_QUAD_GAUSS2 = 2
  ! ZB advection sub-scheme IDs
  integer, parameter :: SCHEME_ADV_AR1D     = 1  ! "AR1D"
  integer, parameter :: SCHEME_ADV_AM       = 2  ! "AM"
  integer, parameter :: SCHEME_ADV_AMISO    = 3  ! "AMISO"
  integer, parameter :: SCHEME_ADV_ARMD     = 4  ! "ARMD"
  integer, parameter :: SCHEME_ADV_ARMDU    = 5  ! "ARMDU"
  integer, parameter :: SCHEME_ADV_ARMDM    = 6  ! "ARMDM"
  integer, parameter :: SCHEME_ADV_ARMDMAT  = 7  ! "ARMDMAT"
  integer, parameter :: SCHEME_ADV_ARMDUMAT = 8  ! "ARMDUMAT"
  integer, parameter :: SCHEME_ADV_ARMDMMAT = 9  ! "ARMDMMAT"
  integer, parameter :: SCHEME_ADV_ARMDWIP     = 10  ! "ARMDWIP"
  ! ZB Lagrange sub-scheme IDs
  integer, parameter :: SCHEME_LAG_LS  = 1  ! "LS"
  integer, parameter :: SCHEME_LAG_LSU = 2  ! "LSU"
  integer, parameter :: SCHEME_LAG_LSM = 3  ! "LSM"
  integer, parameter :: SCHEME_LAG_LSWIP = 4  ! "LSWIP"
  integer, parameter :: SCHEME_LAG_LPP = 5  ! "LPP"
  integer, parameter :: SCHEME_LAG_LVPPP = 6  ! "LVPPP"
  integer, parameter :: SCHEME_LAG_LS1D = 7  ! "LS1D"
  integer, parameter :: SCHEME_LAG_LPF  = 8  ! "LPF"
  ! Runtime scheme selection (set by init_bc_flags)
  integer :: scheme_id = 0
  integer :: scheme_adv_id = 0
  integer :: scheme_lag_id = 0

  !Space
  integer(kind=ENTIER) :: order = 1
  logical :: use_aho_reconstruction = .FALSE.
  logical :: second_order = .FALSE.
  integer(kind=ENTIER) :: method = 4

  !Scheme
  character(len=255) :: scheme = ""
  character(len=32) :: subface_quadrature = "simpson"
  integer :: subface_quadrature_id = SUBFACE_QUAD_SIMPSON
  logical :: exclude_bound_vert = .FALSE.
  logical :: subface_quad = .TRUE.
  integer(kind=ENTIER) :: bc_style = 1
  logical :: boundary_2d = .FALSE.
  logical :: activate_diffusion
  logical :: local_time_step = .TRUE.

  !Init
  logical :: init_uniform = .FALSE.
  real(kind=DOUBLE), dimension(5) :: sol_uniform
  logical :: init_isentropic_vortex = .FALSE.
  logical :: init_gresho = .FALSE.
  logical :: init_potential_flow_2d = .FALSE.
  logical :: init_potential_flow_3d = .FALSE.
  logical :: compute_error = .FALSE.
  logical :: error_2d = .FALSE.
  real(kind=DOUBLE) :: error_2d_h = 0.025_DOUBLE
  logical :: thermal_couette = .false. !Computes error
  logical :: init_1drp
  real(kind=DOUBLE) :: x1drp
  real(kind=DOUBLE), dimension(5) :: sol_w_1drp_l, sol_w_1drp_r
  ! Cylindrical Riemann problem, interface r = rd (1 + a cos(k theta)) (as subfvns)
  logical :: init_sod_cyl = .false.
  ! aho: LS gradient fit at boundary vertices (default: zero-gradient phantom)
  logical :: gg_boundary_ls = .false.
  ! multi_point: wall faces of a vertex use the vertex wall normal in the nodal velocity solve
  logical :: mp_wall_vertex_normal = .false.
  ! aho WENO floor eps = aho_eps_h * h_local (0: constant eps_weight_num = 1e-2)
  real(kind=DOUBLE) :: aho_eps_h = 0.0_DOUBLE
  ! .true.: Hessian WENO weights use the gradient level's OI (indicator of the conservative field)
  logical :: hess_oi_grad = .false.
  ! >0: quadratic-exact cell gradient at order 3 (n passes: correct, rebuild Hessian, correct again)
  integer(kind=ENTIER) :: grad_2exact = 0
  ! o3 multi_point: quadratic-exact nodal gradient + point-value node state for the nodal velocity polynomial
  logical :: mp_node_2exact = .false.
  logical :: mp_e_face = .false., mp_v_face = .false.  ! DIAG temporaire
  ! .true.: continuous scaling of slope and curvature keeping rho, p > theta_floor * cell average at the
  ! Gauss points and vertices (Zhang-Shu), instead of zeroing them when one point is not admissible
  logical :: smooth_positivity = .false.
  ! .true.: WENO indicator = sum of the relative variations of each variable (needs oi_cell_variation)
  logical :: oi_per_variable = .false.
  real(kind=DOUBLE) :: theta_floor = 1.0e-2_DOUBLE
  ! cell derivatives: 'aho' (compute_next_order_derivative) or 'gg2' (silvia_derivatives_module)
  character(len=8) :: deriv_method = 'aho'
  logical :: cw_ready = .false.
  ! subfvnssilvia: Anderson acceleration of the pseudo-time iterations (subfvns), depth and first iteration
  logical :: use_anderson = .false.
  integer :: aa_depth = 5, aa_start = 0
  ! >= 0: rho, p at the check points kept in [m - r (M - m), M + r (M - m)], m, M over the vertex neighbours
  real(kind=DOUBLE) :: bound_relax = -1.0_DOUBLE
  ! smooth bound, excesses summed over the points: 1 no scaling in [m, M], tanh saturation to M + r (M - m) ;
  ! 2 no scaling up to M + r (M - m), saturation at M + 2 r (M - m) (smooth extrema untouched), no hard bound
  integer(kind=ENTIER) :: bound_smooth = 0
  ! subfvns limiter: rho, p within 1 % of the vertex-neighbour extrema (order 2 at the vertices, order 3 at the check points)
  logical :: deriv_ready = .false.
  ! gg2: boundary sub-faces closing the vertex contours and their states (set by the caller, variables of prim)
  logical, allocatable :: deriv_bclose(:)
  ! cells with a wall face (set by the caller): no relaxed bound, the extremum of an isothermal wall lies on it
  logical, allocatable :: bound_exempt(:)
  ! gg2 diagnostic: cells with a wall vertex kept at order 1 (as the aho chain does)
  logical :: wall_cells_o1 = .false.
  ! order 3 diagnostic: Hessians set to zero, 1 in the cells touching a wall, 2 everywhere (linear-exact gradients),
  ! 3 everywhere (corrected gradients), 4 uncorrected gradients, 5 if aspect > 5, 6 if aspect <= 5
  integer(kind=ENTIER) :: hess_cut = 0
  ! order 3: multi-resolution WENO blend of the quadratic (g3, H) and linear (g2) gg2 polynomials
  logical :: mr_weno = .false.
  real(kind=DOUBLE) :: mr_gamma = 10.0_DOUBLE/11.0_DOUBLE, mr_eps = 1.0e-10_DOUBLE
  real(kind=DOUBLE), allocatable :: mr_sig(:)
  ! pseudo-time relaxation of the cell derivatives: d^n = (1 - der_relax) d_weno^n + der_relax d^(n-1),
  ! one memory per stage (relax_slot set by the caller, 0: no relaxation, memory untouched)
  real(kind=DOUBLE) :: der_relax = 0.0_DOUBLE
  integer(kind=ENTIER) :: relax_slot = 1
  real(kind=DOUBLE), allocatable :: rel_g(:, :, :, :), rel_h(:, :, :, :, :)
  logical :: rel_set(2) = .false.
  real(kind=DOUBLE), allocatable :: deriv_ub(:, :)
  integer(kind=ENTIER) :: n_theta = 0       ! owned cells limited at the last call (this rank)
  real(kind=DOUBLE) :: theta_min = 1.0_DOUBLE
  ! diagnostic: theta of each cell at the last order-3 limiting
  real(kind=DOUBLE), allocatable :: diag_theta(:)
  ! Nodal-gradient error of the 6 quadratic monomials, per vertex (geometry only)
  real(kind=DOUBLE), dimension(:, :, :), allocatable :: q2_err
  logical, dimension(:), allocatable :: q2_ok
  real(kind=DOUBLE) :: sod_cyl_rd = 0.4_DOUBLE, sod_cyl_a = 0.0_DOUBLE, sod_cyl_k = 0.0_DOUBLE

  !Restart
  logical :: init_restart = .FALSE.
  integer(kind=ENTIER) :: restart_iter=0
  real(kind=DOUBLE) :: restart_time=0.0, restart_cpu_time=0.0
  character(len=255) :: restart_file
  integer(kind=ENTIER) :: id_vtk_restart = 0

  logical :: init_sedov = .FALSE.
  real(kind=DOUBLE) :: r_sedov

  logical :: init_kelvin = .FALSE.
  logical :: init_double_mach = .FALSE.

  ! Triple-point shock interaction (single material, gamma = 1.4)
  logical :: init_triple_point = .FALSE.

  !Writes a file containing for each vertex &
  !the cell size associated (for salome adaptation)
  logical :: write_cell_size = .FALSE.
  real(kind=DOUBLE) :: delta_mach_imp=1.0

  !Output on surface tag coeffs_surf
  logical :: compute_coeffs = .FALSE.
  integer(kind=ENTIER) :: coeffs_surf = 0
  real(kind=DOUBLE) :: pinf = 0., rhoinf = 0., vinf = 0.

  !Raw plot of solution for each cell
  logical :: plot_solution_dat = .FALSE.
  real(kind=DOUBLE) :: xmin_dat, xmax_dat
  real(kind=DOUBLE) :: ymin_dat, ymax_dat
  real(kind=DOUBLE) :: zmin_dat, zmax_dat

  !Residual output
  logical :: write_residual = .TRUE.
  integer(kind=ENTIER) :: n_iter_residual=100

  !Print residual every n_iter_print
  integer(kind=ENTIER) :: n_iter_print = 1
  integer(kind=ENTIER) :: n_iter_write_sol = 100

  !Final residual
  real(kind=DOUBLE) :: final_res = 1e-4_DOUBLE
  integer(kind=ENTIER) :: n_max_iter = 10000

  public :: read_input_parameters
  public :: init_sol
  public :: compute_dt
  public :: compute_rhs
  public :: compute_cell_moments
  public :: primit_to_conserv
  public :: conserv_to_primit
  public :: print_bcs
  public :: count_elems
  public :: reconstruct, reconstruction

  ! Cache of each cell's own second geometric moment about its centroid,
  ! M_jk(i) = (1/V_i) * int_cell (x_j - xc_j)(x_k - xc_k) dV -- a pure
  ! mesh-geometry quantity, independent of order/field, computed once by
  ! compute_cell_moments (called from euler_ho_main right after
  ! compute_geometry_mesh) and read by reconstruct() at order 3. See the
  ! header comment above reconstruct() for why it is needed.
  real(kind=DOUBLE), dimension(:, :, :), allocatable :: cell_moment

contains

  subroutine read_input_parameters(filename)
    implicit none

    character(len=*), intent(in) :: filename

    integer(kind=ENTIER) :: funit

    namelist /INPUT_PARAM/ &
      meshfile_path, meshfile, &
      rescale, rescale_factor, &
      periodic_mesh, &
      use_cylinder_map, dim_cylinder_map, &
      n_bc, bc_name, bc_type, bc_val, &
      bc_type_V, bc_val_V, bc_type_T, bc_val_T, &
      n_iter_print, n_iter_write_sol, &
      order, use_aho_reconstruction, deriv_method, smooth_positivity, theta_floor, bound_relax, bound_smooth, &
      use_anderson, aa_depth, aa_start, &
      second_order, method, &
      scheme, subface_quadrature, exclude_bound_vert, &
      subface_quad, &
      activate_diffusion, &
      local_time_step, &
      bc_style, boundary_2d, &
      write_residual, n_iter_residual, &
      final_res, n_max_iter, &
      init_uniform, sol_uniform, &
      init_sedov, r_sedov, &
      init_isentropic_vortex, &
      init_gresho, &
      init_potential_flow_2d, &
      init_potential_flow_3d, &
      init_kelvin, &
      init_double_mach, &
      init_triple_point, &
      init_1drp, sol_w_1drp_l, sol_w_1drp_r, x1drp, &
      init_sod_cyl, sod_cyl_rd, sod_cyl_a, sod_cyl_k, gg_boundary_ls, mp_wall_vertex_normal, aho_eps_h, hess_oi_grad, grad_2exact, mp_node_2exact, mp_e_face, mp_v_face, &
      compute_error, error_2d, error_2d_h, &
      n_iter_write_sol, &
      init_restart, restart_file, id_vtk_restart, &
      compute_coeffs, pinf, rhoinf, vinf, coeffs_surf, &
      plot_solution_dat, &
      xmin_dat, xmax_dat, &
      ymin_dat, ymax_dat, &
      zmin_dat, zmax_dat, &
      write_cell_size, &
      delta_mach_imp, &
      mu_p, Cv_p, use_sutherland, &
      mu0, T0, &
      cfl, tmax, &
      thermal_couette

    open (newunit=funit, file=trim(adjustl(filename)))
    read (nml=INPUT_PARAM, unit=funit)
    close (unit=funit)
    if (deriv_method /= 'aho' .and. deriv_method /= 'cweno') error stop "INPUT_PARAM: deriv_method must be 'aho' or 'cweno'"
    if (deriv_method == 'cweno' .and. order /= 3) error stop "INPUT_PARAM: deriv_method='cweno' needs order=3"
  end subroutine read_input_parameters

  subroutine init_flags()
    implicit none

    integer :: i, p1, p2
    character(len=255) :: t, t_adv, t_lag
    logical :: recognized

    allocate(bc_V_id(n_bc), bc_T_id(n_bc), bc_euler_id(n_bc))
    do i = 1, n_bc
      t = trim(adjustl(bc_type_V(i)))
      if (t == "dirichlet") then
        bc_V_id(i) = BC_V_DIRICHLET
      else if (t == "neumann" .or. t == "") then
        bc_V_id(i) = BC_V_NEUMANN
      else
        print *, "ERROR: bc_type_V unrecognized for BC ", i, ": '", trim(t), "'"
        error stop
      end if
      t = trim(adjustl(bc_type_T(i)))
      if (t == "dirichlet") then
        bc_T_id(i) = BC_T_DIRICHLET
      else if (t == "neumann" .or. t == "") then
        bc_T_id(i) = BC_T_NEUMANN
      else
        print *, "ERROR: bc_type_T unrecognized for BC ", i, ": '", trim(t), "'"
        error stop
      end if
      t = trim(adjustl(bc_type(i)))
      if (t == "wall" .or. t == "") then
        bc_euler_id(i) = BC_EULER_WALL
      else if (t == "adherence_wall") then
        bc_euler_id(i) = BC_EULER_ADHERENCE_WALL
      else if (t == "freestream") then
        bc_euler_id(i) = BC_EULER_FREESTREAM
      else if (t == "outflowsupersonic") then
        bc_euler_id(i) = BC_EULER_OUTFLOWSUPERSONIC
      else if (t == "inflow_pond") then
        bc_euler_id(i) = BC_EULER_INFLOW_POND
      else if (t == "inout_double_mach") then
        bc_euler_id(i) = BC_EULER_INOUT_DOUBLE_MACH
      else if (t == "double_mach_bottom") then
        bc_euler_id(i) = BC_EULER_DOUBLE_MACH_BOTTOM
      else if (t == "potential_flow_2d") then
        bc_euler_id(i) = BC_EULER_POTENTIAL_FLOW_2D
      else if (t == "potential_flow_3d") then
        bc_euler_id(i) = BC_EULER_POTENTIAL_FLOW_3D
      else
        print *, "ERROR: bc_type unrecognized for BC ", i, ": '", trim(t), "'"
        error stop
      end if
    end do
    ! Parse scheme string to integer ID
    t = trim(adjustl(scheme))
    if (t == "multi_point") then
      scheme_id = SCHEME_MULTI_POINT
    else if (t == "multi_point_iso") then
      scheme_id = SCHEME_MULTI_POINT_ISO
    else if (t == "three_wave") then
      scheme_id = SCHEME_THREE_WAVE
    else if (t == "two_wave") then
      scheme_id = SCHEME_TWO_WAVE
    else if (t == "modified_three_wave") then
      scheme_id = SCHEME_MODIFIED_THREE_WAVE
    else
      print *, "ERROR: scheme unrecognized: '", trim(t), "'"
      error stop
    end if

    t = trim(adjustl(subface_quadrature))
    if (t == "simpson") then
      subface_quadrature_id = SUBFACE_QUAD_SIMPSON
    else if (t == "gauss" .or. t == "gauss2") then
      subface_quadrature_id = SUBFACE_QUAD_GAUSS2
    else
      print *, "ERROR: subface_quadrature must be 'simpson' or 'gauss': '", trim(t), "'"
      error stop
    end if
  end subroutine init_flags

  pure function primit_to_conserv(w) result(u)
    implicit none

    real(kind=DOUBLE), dimension(5), intent(in) :: w
    real(kind=DOUBLE), dimension(5) :: u

    u(1) = w(1)
    u(2:4) = w(2:4)*w(1)
    u(5) = w(5)/(gamma - 1) &
      + 0.5_DOUBLE*w(1)*(w(2)**2 + w(3)**2 + w(4)**2)
  end function primit_to_conserv

  pure function conserv_to_primit(u) result(w)
    implicit none

    real(kind=DOUBLE), dimension(5), intent(in) :: u
    real(kind=DOUBLE), dimension(5) :: w

    w(1) = u(1)
    w(2:4) = u(2:4)/u(1)
    w(5) = (gamma - 1)*(u(5) &
      - 0.5_DOUBLE*w(1)*(w(2)**2 + w(3)**2 + w(4)**2))
  end function conserv_to_primit

  pure subroutine sol_gresho_mach(x, w, mach)
    implicit none

    real(kind=DOUBLE), dimension(3), intent(in) :: x
    real(kind=DOUBLE), dimension(5), intent(inout) :: w
    real(kind=DOUBLE), intent(in) :: mach

    real(kind=DOUBLE) :: w_gresho, p_gresho, r
    real(kind=DOUBLE), dimension(3) :: coord2

    w_gresho = 0.2_DOUBLE
    p_gresho = 1.0_DOUBLE/(gamma*mach**2)

    coord2(:) = x - (/0._DOUBLE, 0._DOUBLE, 0._DOUBLE/)
    r = norm2(coord2(:2))

    if (r < w_gresho) then
      w(1) = 1.0_DOUBLE
      w(2) = -5.0_DOUBLE*coord2(2)
      w(3) = 5.0_DOUBLE*coord2(1)
      w(4) = 0.0_DOUBLE
      w(5) = p_gresho + 12.5_DOUBLE*r**2
    else if (r > 1.0_DOUBLE*w_gresho .and. r < 2.0_DOUBLE*w_gresho) then
      w(1) = 1.0_DOUBLE
      w(2) = (5.0_DOUBLE - 2.0_DOUBLE/r)*coord2(2)
      w(3) = (-5.0_DOUBLE + 2.0_DOUBLE/r)*coord2(1)
      w(4) = 0.0_DOUBLE
      w(5) = p_gresho + 12.5_DOUBLE*r**2 + &
        4.0_DOUBLE - 20.0_DOUBLE*r + 4.0_DOUBLE*log(5.0_DOUBLE*r)
    else
      w(1) = 1.0_DOUBLE
      w(2) = 0.0_DOUBLE
      w(3) = 0.0_DOUBLE
      w(4) = 0.0_DOUBLE
      w(5) = p_gresho - 2.0_DOUBLE + 4.0_DOUBLE*log(2.0_DOUBLE)
    end if
  end subroutine sol_gresho_mach

  pure subroutine sol_gresho_mach_C2(x, w, mach)
    implicit none

    real(kind=DOUBLE), dimension(3), intent(in) :: x
    real(kind=DOUBLE), dimension(5), intent(inout) :: w
    real(kind=DOUBLE), intent(in) :: mach

    real(kind=DOUBLE) :: w_gresho_1, w_gresho_2, rho_gresho, p_gresho, r, u_ang, p_add, y
    real(kind=DOUBLE), dimension(3) :: coord2

    w_gresho_1 = 0.2_DOUBLE
    w_gresho_2 = 0.4_DOUBLE
    rho_gresho = 1.0_DOUBLE
    p_gresho = rho_gresho/(gamma*mach**2)

    coord2(:) = x - (/0._DOUBLE, 0._DOUBLE, 0._DOUBLE/)
    r = norm2(coord2(:2))

    if ( r<=w_gresho_1 ) then
      u_ang = r**3 * ( 18750.0_DOUBLE * r**2 - 9375.0_DOUBLE * r + 1250.0_DOUBLE)
      p_add = 1.0_DOUBLE/168.0_DOUBLE * 390625.0_DOUBLE * r**6 * &
             (15120.0_DOUBLE * r**4 - 16800.0_DOUBLE * r**3 + 7245.0_DOUBLE * r**2 & 
            - 1440.0_DOUBLE * r + 112.0_DOUBLE)
    else if ( r<=w_gresho_2 ) then
      u_ang = (5.0_DOUBLE * r - 2.0_DOUBLE) * (5.0_DOUBLE * r - 2.0_DOUBLE) &
            * (5.0_DOUBLE * r - 2.0_DOUBLE) * (-15.0_DOUBLE * r - 6.0_DOUBLE &
            * (5.0_DOUBLE * r - 1.0_DOUBLE) * (5.0_DOUBLE * r - 1.0_DOUBLE) + 2.0_DOUBLE )
      p_add = 35156250.0_DOUBLE * r**10 - 117187500.0_DOUBLE * r**9 & 
            + 1400390625.0_DOUBLE/8.0_DOUBLE * r**8 - 154687500.0_DOUBLE * r**7 &
            + 269843750.0_DOUBLE/3.0_DOUBLE * r**6 - 36240000.0_DOUBLE * r**5 &
            + 10387500.0_DOUBLE * r**4 - 6440000.0_DOUBLE/3.0_DOUBLE * r**3 &
            + 324000.0_DOUBLE * r**2 - 38400.0_DOUBLE * r &
            + 1024.0_DOUBLE * log(r) + 1024.0_DOUBLE * log(5.0_DOUBLE) + 283739.0_DOUBLE/105.0_DOUBLE
    else
      u_ang = 0.0_DOUBLE
      y = 2.0_DOUBLE/5.0_DOUBLE
      p_add = 35156250.0_DOUBLE * y**10 - 117187500.0_DOUBLE * y**9 &
            + 1400390625.0_DOUBLE/8.0_DOUBLE * y**8 - 154687500.0_DOUBLE * y**7 &
            + 269843750.0_DOUBLE/3.0_DOUBLE * y**6 - 36240000.0_DOUBLE * y**5 &
            + 10387500.0_DOUBLE * y**4 - 6440000.0_DOUBLE/3.0_DOUBLE * y**3 &
            + 324000.0_DOUBLE * y**2 - 38400.0_DOUBLE * y &
            + 1024.0_DOUBLE * log(y) + 1024.0_DOUBLE * log(5.0_DOUBLE) + 283739./105.
    end if

    w(1) = rho_gresho
    w(2) = -coord2(2)*u_ang
    w(3) =  coord2(1)*u_ang
    w(4) = 0.0_DOUBLE
    w(5) = p_gresho + p_add
  end subroutine sol_gresho_mach_C2

  pure subroutine sol_isentropic_vortex(coord, w, t)
    implicit none

    real(kind=DOUBLE), intent(in) :: t
    real(kind=DOUBLE), dimension(3), intent(in) :: coord
    real(kind=DOUBLE), dimension(5), intent(inout) :: w

    real(kind=DOUBLE), dimension(3) :: center_coord, vel
    real(kind=DOUBLE) :: beta, r

    beta = 5.0_DOUBLE
    vel(:) = (/0.0_DOUBLE, 0.0_DOUBLE, 0.0_DOUBLE/)
    center_coord(:) = (/0.0_DOUBLE, 0.0_DOUBLE, 0.0_DOUBLE/) + vel*t
    r = (coord(1) - center_coord(1))**2 + (coord(2) - center_coord(2))**2
    w(1) = 1.0_DOUBLE*(1.0_DOUBLE - ((gamma - 1)*beta**2)/(8.0_DOUBLE*gamma*pi**2)* &
      exp(1.0_DOUBLE - r))**(1.0_DOUBLE/(gamma - 1.0_DOUBLE))
    w(2) = vel(1) &
      - (coord(2) - center_coord(2))*beta/(2.0_DOUBLE*pi)*exp(0.5_DOUBLE*(1.0_DOUBLE - r))
    w(3) = vel(2) &
      + (coord(1) - center_coord(1))*beta/(2.0_DOUBLE*pi)*exp(0.5_DOUBLE*(1.0_DOUBLE - r))
    w(4) = 0.0_DOUBLE
    w(5) = w(1)**gamma
  end subroutine sol_isentropic_vortex

  subroutine init_sol(mesh, qpw, sol, num_procs)
    use mpi
    type(mesh_type), intent(in)    :: mesh
    real(kind=DOUBLE), dimension(:,:,:), intent(in) :: qpw
    real(kind=DOUBLE), dimension(5, mesh%n_elems), intent(out) :: sol
    integer, intent(in) :: num_procs

    integer(kind=ENTIER) :: i, kf, iface_loc, n_fv, k, q
    integer :: mpi_ierr
    real(kind=DOUBLE), dimension(5) :: w, wq
    real(kind=DOUBLE), dimension(3) :: xc
    real(kind=DOUBLE), dimension(:, :), allocatable :: qpts_v, fc, vcoords
    real(kind=DOUBLE), dimension(:),    allocatable :: qwts_v
    real(kind=DOUBLE) :: area_q, radius, rmin, rmin_global

    if (init_uniform) then
      do i = 1, mesh%n_elems
        sol(:, i) = primit_to_conserv(sol_uniform)
      end do
    else if (init_sod_cyl) then
      do i = 1, mesh%n_elems
        radius = sod_cyl_rd*(1.0_DOUBLE + sod_cyl_a*cos(sod_cyl_k*atan2(mesh%elem(i)%coord(2), mesh%elem(i)%coord(1))))
        if (norm2(mesh%elem(i)%coord(1:2)) < radius) then
          sol(:, i) = primit_to_conserv(sol_w_1drp_l)
        else
          sol(:, i) = primit_to_conserv(sol_w_1drp_r)
        end if
      end do
    else if (init_1drp) then
      do i = 1, mesh%n_elems
        if( mesh%elem(i)%coord(1) < x1drp ) then
          sol(:, i) = primit_to_conserv(sol_w_1drp_l)
        else 
          sol(:, i) = primit_to_conserv(sol_w_1drp_r)
        end if
      end do
    else if (init_isentropic_vortex) then
      do i = 1, mesh%n_elems
        if (order<=2) then
          call sol_isentropic_vortex(mesh%elem(i)%coord, w, 0.0_DOUBLE)
          sol(:, i) = primit_to_conserv(w)
        else
          ! For order >= 3 initialize the finite-volume state with the
          ! cell average of the exact conservative solution
          sol(:, i) = 0.0_DOUBLE
          do q = 1, size(qpw,DIM=2)
            call sol_isentropic_vortex(qpw(1:3,q,i), wq, 0.0_DOUBLE)
            sol(:, i) = sol(:, i) + qpw(4,q,i) * primit_to_conserv(wq)
          end do
          sol(:, i) = sol(:, i) / mesh%elem(i)%volume
        end if
      end do
    else if (init_gresho) then
      do i = 1, mesh%n_elems
        if (order <= 2) then
          call sol_gresho_mach(mesh%elem(i)%coord, w, 1.0_DOUBLE)
          sol(:, i) = primit_to_conserv(w)
        else
          sol(:, i) = 0.0_DOUBLE
          do q = 1, size(qpw, DIM=2)
            call sol_gresho_mach(qpw(1:3,q,i), wq, 1.0_DOUBLE)
            sol(:, i) = sol(:, i) + qpw(4,q,i) * primit_to_conserv(wq)
          end do
          sol(:, i) = sol(:, i) / mesh%elem(i)%volume
        end if
      end do
    else if (init_sedov) then
      ! 2D Sedov blast: quiescent unit-density gas and a small ambient
      ! pressure, with the standard blast energy deposited in the cell
      ! nearest the origin. The odd number of cells per side gives one
      ! unique central cell on a Cartesian mesh.
      rmin = huge(1.0_DOUBLE)
      do i = 1, mesh%n_elems
        if (boundary_2d) then
          radius = norm2(mesh%elem(i)%coord(1:2))
        else
          radius = norm2(mesh%elem(i)%coord)
        end if
        rmin = min(rmin, radius)
        w = (/1.0_DOUBLE, 0.0_DOUBLE, 0.0_DOUBLE, 0.0_DOUBLE, 1.0e-12_DOUBLE/)
        sol(:, i) = primit_to_conserv(w)
      end do

      rmin_global = rmin
      if (num_procs > 1) then
        call MPI_ALLREDUCE(MPI_IN_PLACE, rmin_global, 1, MPI_DOUBLE, MPI_MIN, &
                           MPI_COMM_WORLD, mpi_ierr)
      end if

      do i = 1, mesh%n_elems
        if (boundary_2d) then
          radius = norm2(mesh%elem(i)%coord(1:2))
        else
          radius = norm2(mesh%elem(i)%coord)
        end if
        if (abs(radius - rmin_global) < 1.0e-14_DOUBLE) then
          sol(:, i) = (/1.0_DOUBLE, 0.0_DOUBLE, 0.0_DOUBLE, 0.0_DOUBLE, &
                        0.984042_DOUBLE / mesh%elem(i)%volume/)
        end if
      end do
    end if
  end subroutine init_sol

  subroutine compute_dt(mesh, sum_lambda, dt)
    type(mesh_type), intent(in) :: mesh
    real(kind=DOUBLE), dimension(mesh%n_elems), intent(in) :: sum_lambda
    real(kind=DOUBLE) :: dt, dt_i
    integer(kind=ENTIER) :: i

    dt = huge(1.0_DOUBLE)
    do i = 1, mesh%n_elems
      if (.not. mesh%elem(i)%is_ghost .and. sum_lambda(i) > 0.0_DOUBLE) then 
        dt_i = cfl * mesh%elem(i)%volume / sum_lambda(i)
        ! print*, 'elem=', i, 'sum_lambda=', sum_lambda(i), 'dt_i=',dt_i
        dt = min(dt, dt_i)
      end if
    end do
  end subroutine compute_dt

  subroutine compute_rhs(mesh, qpw, sol, prim, grad, hess, grad_p, hess_p, rhs, sum_lambda, t, &
      num_procs, mpi_send_recv)
    type(mesh_type), intent(in) :: mesh
    real(kind=DOUBLE), dimension(:, :, :), intent(in) :: qpw
    real(kind=DOUBLE), dimension(5, mesh%n_elems), intent(in)  :: sol
    real(kind=DOUBLE), dimension(5, mesh%n_elems), intent(in)  :: prim
    real(kind=DOUBLE), dimension(5, 3, mesh%n_elems), intent(inout) :: grad
    real(kind=DOUBLE), dimension(:, :, :, :), allocatable, intent(inout) :: hess
    real(kind=DOUBLE), dimension(5, 3, mesh%n_vert), intent(inout) :: grad_p
    real(kind=DOUBLE), dimension(:, :, :, :), allocatable, intent(inout) :: hess_p
    real(kind=DOUBLE), dimension(5, mesh%n_elems), intent(out) :: rhs
    real(kind=DOUBLE), dimension(mesh%n_elems),    intent(out) :: sum_lambda
    real(kind=DOUBLE), intent(in) :: t
    integer, intent(in) :: num_procs
    type(mpi_send_recv_type), intent(inout) :: mpi_send_recv

    integer(kind=ENTIER) :: i
    real(kind=DOUBLE), dimension(5, mesh%n_elems) :: reconstruction_data

    grad = 0.0_DOUBLE
    hess = 0.0_DOUBLE
    grad_p = 0.0_DOUBLE
    if (allocated(hess_p)) hess_p = 0.0_DOUBLE
    reconstruction_data = prim
    if (order >= 3) reconstruction_data = sol
    if (order >= 2) call reconstruction(mesh, qpw, reconstruction_data, grad, hess, grad_p, hess_p, &
      num_procs, mpi_send_recv)

    rhs        = 0.0_DOUBLE
    sum_lambda = 0.0_DOUBLE
    if (subface_quad) then
      call subface_flux_loop(mesh, qpw, sol, reconstruction_data, grad, hess, grad_p, hess_p, &
      rhs, sum_lambda, t)
    else
      call face_flux_loop(mesh, qpw, sol, reconstruction_data, grad, hess, grad_p, hess_p, &
      rhs, sum_lambda, t)
    end if

    do i = 1, mesh%n_elems
      rhs(:, i) = rhs(:, i) / mesh%elem(i)%volume
    end do
  end subroutine compute_rhs

  subroutine subface_flux_loop(mesh, qpw, sol, prim, grad, hess, grad_p, hess_p, rhs, sum_lambda, t)
    use ns_euler_rs_module, only: compute_lambdas_and_solve_nodal_ener_xq, multi_point_ener_silvia

    implicit none

    type(mesh_type), intent(in) :: mesh
    real(kind=DOUBLE), dimension(:, :, :), intent(in) :: qpw
    real(kind=DOUBLE), dimension(5, mesh%n_elems), intent(in)  :: sol, prim
    real(kind=DOUBLE), dimension(5, 3, mesh%n_elems), intent(in) :: grad
    real(kind=DOUBLE), dimension(:, :, :, :), allocatable, intent(in) :: hess
    real(kind=DOUBLE), dimension(5, 3, mesh%n_vert), intent(in) :: grad_p
    real(kind=DOUBLE), dimension(:, :, :, :), allocatable, intent(in) :: hess_p
    real(kind=DOUBLE), dimension(5, mesh%n_elems), intent(inout) :: rhs
    real(kind=DOUBLE), dimension(mesh%n_elems),    intent(inout) :: sum_lambda
    real(kind=DOUBLE), intent(in) :: t

    integer(kind=ENTIER) :: iface, il, ir, iv, i, j, k, m, id_sub_face
    real(kind=DOUBLE), dimension(3) :: norm, xface
    real(kind=DOUBLE), dimension(5) :: wL, wR, sol_l, sol_r
    real(kind=DOUBLE), dimension(5,2) :: lr_flux

    integer(kind=ENTIER) :: ng
    real(kind=DOUBLE), dimension(:, :), allocatable :: sol_w_l, sol_w_r, norm_list, xq_list
    real(kind=DOUBLE), dimension(:), allocatable :: lambda_l, lambda_r, weight
    real(kind=DOUBLE), dimension(3) :: v_node, v_node_avg, v_node_q, grade_node, dx_node_q
    real(kind=DOUBLE), dimension(3, 3) :: gradv_node
    real(kind=DOUBLE), dimension(3, 3, 3) :: hessv_node
    real(kind=DOUBLE), dimension(3, 3) :: hesse_node
    real(kind=DOUBLE), dimension(5) :: u_node_avg
    real(kind=DOUBLE) :: rho_node_avg, vol_sum, er, el, e_node, e_node_q
    real(kind=DOUBLE) :: vn_nodal, sl, sr, area


    do i = 1, mesh%n_vert

      !Compute LR for every subface
      ng = mesh%vert(i)%n_sub_faces_neigh
      allocate(sol_w_l(5, ng))
      allocate(sol_w_r(5, ng))
      allocate(lambda_l(ng))
      allocate(lambda_r(ng))
      allocate(weight(ng))
      allocate(norm_list(3, ng))
      allocate(xq_list(3, ng))
    

      do j = 1, mesh%vert(i)%n_sub_faces_neigh
        id_sub_face = mesh%vert(i)%sub_face_neigh(j)
        il   = mesh%sub_face(id_sub_face)%left_elem_neigh
        ir   = mesh%sub_face(id_sub_face)%right_elem_neigh
        norm = mesh%sub_face(id_sub_face)%norm
        area = mesh%sub_face(id_sub_face)%area

        ! The nodal multi-point solve uses the first quadrature point.
        wL = reconstruct(prim, grad, hess, il, qpw(1:3,1,id_sub_face), mesh%elem(il)%coord)
        if (ir > 0) then
          wR = reconstruct(prim, grad, hess, ir, qpw(1:3,1,id_sub_face), mesh%elem(ir)%coord)
        else
          sol_l = primit_to_conserv(wL)
          call compute_right_state(mesh, id_sub_face, ir, sol_l, sol_r)
          wR = conserv_to_primit(sol_r)
        end if

        sol_w_l(:, j) = wL
        sol_w_r(:, j) = wR
        lambda_l(j) = 0.0_DOUBLE
        lambda_r(j) = 0.0_DOUBLE
        weight(j) = qpw(4,1,id_sub_face)
        norm_list(:, j) = norm
        xq_list(:, j) = qpw(1:3,1,id_sub_face)
      end do

      ! grad_p is primitive at order 2 and conservative at order 3+.
      gradv_node = 0.0_DOUBLE
      grade_node = 0.0_DOUBLE
      hessv_node = 0.0_DOUBLE
      hesse_node = 0.0_DOUBLE
      if (order == 2) then
        gradv_node = grad_p(2:4, :, i)

        ! Recover the nodal energy gradient from the flux balance.
        grade_node = 0.0_DOUBLE
        do j = 1, mesh%vert(i)%n_sub_faces_neigh
          id_sub_face = mesh%vert(i)%sub_face_neigh(j)
          il   = mesh%sub_face(id_sub_face)%left_elem_neigh
          ir   = mesh%sub_face(id_sub_face)%right_elem_neigh
          norm = mesh%sub_face(id_sub_face)%norm
          area = mesh%sub_face(id_sub_face)%area
          sol_l = sol(:, il)
          if ( ir > 0 ) then
            sol_r = sol(:, ir)
          else
            call compute_right_state(mesh, id_sub_face, ir, sol_l, sol_r)
          end if
          er = sol_r(5)/sol_r(1)
          el = sol_l(5)/sol_l(1)
          grade_node = grade_node + area*(er-el)*norm
        end do
        grade_node = grade_node / mesh%vert(i)%volume

      else if ( order == 3 ) then
        u_node_avg = 0.0_DOUBLE
        vol_sum = 0.0_DOUBLE
        do j = 1, mesh%vert(i)%n_elems_neigh
          il = mesh%vert(i)%elem_neigh(j)
          u_node_avg = u_node_avg + mesh%elem(il)%volume * sol(:, il)
          vol_sum = vol_sum + mesh%elem(il)%volume
        end do
        if (vol_sum > 0.0_DOUBLE) then
          u_node_avg = u_node_avg / vol_sum
          rho_node_avg = max(u_node_avg(1), tiny(1.0_DOUBLE))
          v_node_avg = u_node_avg(2:4) / rho_node_avg
          do j = 1, 3
            gradv_node(:, j) = (grad_p(2:4, j, i) - v_node_avg * grad_p(1, j, i)) / rho_node_avg
            grade_node(j) = (grad_p(5, j, i) &
              - (u_node_avg(5) / rho_node_avg) * grad_p(1, j, i)) / rho_node_avg
          end do
          do j = 1, 3
            do m = 1, 3
              hessv_node(:, j, m) = (hess_p(2:4, j, m, i) &
                - v_node_avg * hess_p(1, j, m, i) &
                - gradv_node(:, j) * grad_p(1, m, i) &
                - gradv_node(:, m) * grad_p(1, j, i)) / rho_node_avg
              hesse_node(j, m) = (hess_p(5, j, m, i) &
                - (u_node_avg(5) / rho_node_avg) * hess_p(1, j, m, i) &
                - grade_node(j) * grad_p(1, m, i) &
                - grade_node(m) * grad_p(1, j, i)) / rho_node_avg
            end do
          end do
        else
          gradv_node = 0.0_DOUBLE
        end if
      end if

      ! Solve for nodal velocity using states at the quadrature locations.
      call silvia_solve_nodal_velocity_xq(ng, weight,&
        norm_list, lambda_l, lambda_r, sol_w_l, sol_w_r, v_node, gradv_node, hessv_node, &
         xq_list, mesh%vert(i)%coord)
      ! Wall sub-faces (v* = 0): the mirror ghost doubles the impedance
      ! (lambda_l + lambda_r = 2 lambda_l) while only the interior cell
      ! exchanges energy, so they count with half the weight in the energy
      ! solve. weight is not used after this point.
      do j = 1, ng
        ir = mesh%sub_face(mesh%vert(i)%sub_face_neigh(j))%right_elem_neigh
        if (ir == 0) then
          weight(j) = 0.5_DOUBLE * weight(j)
        else if (ir < 0) then
          if (bc_euler_id(-ir) == BC_EULER_WALL) weight(j) = 0.5_DOUBLE * weight(j)
        end if
      end do
      call compute_lambdas_and_solve_nodal_ener_xq(ng, weight,&
        norm_list, lambda_l, lambda_r, sol_w_l, sol_w_r, e_node, grade_node, hesse_node, &
         xq_list, mesh%vert(i)%coord)

      !Compute flux integral on subface
      do j = 1, mesh%vert(i)%n_sub_faces_neigh
        id_sub_face = mesh%vert(i)%sub_face_neigh(j)
        il   = mesh%sub_face(id_sub_face)%left_elem_neigh
        ir   = mesh%sub_face(id_sub_face)%right_elem_neigh
        norm = mesh%sub_face(id_sub_face)%norm
        area = mesh%sub_face(id_sub_face)%area

        ! The first quadrature point uses MP flux. With Simpson it is the
        ! subface vertex; with Gauss it is the first Gauss point.
        select case (scheme_id)
          case (1)
            ! Same as ns: zero normal nodal velocity on wall sub-faces
            ! (re == 0 is the default wall in compute_right_state)
            dx_node_q = qpw(1:3,1,id_sub_face) - mesh%vert(i)%coord
            v_node_q = v_node + matmul(gradv_node, dx_node_q)
            e_node_q = e_node + dot_product(grade_node, dx_node_q)
            do k = 1, 3
              do m = 1, 3
                v_node_q = v_node_q + 0.5_DOUBLE*hessv_node(:, k, m) &
                  *dx_node_q(k)*dx_node_q(m)
                e_node_q = e_node_q + 0.5_DOUBLE*hesse_node(k, m) &
                  *dx_node_q(k)*dx_node_q(m)
              end do
            end do
            vn_nodal = dot_product(v_node_q, norm)
            if (ir == 0) then
              vn_nodal = 0.0_DOUBLE
            else if (ir < 0) then
              if (bc_euler_id(-ir) == BC_EULER_WALL) vn_nodal = 0.0_DOUBLE
            end if
            call multi_point_ener_silvia(sol_w_l(:, j), sol_w_r(:, j), norm, lr_flux, vn_nodal, e_node_q, &
              lambda_l(j), lambda_r(j), sl, sr)
            ! lr_flux is per unit area; lr_flux(:, 2) is already the right cell's
            ! outgoing flux (multi_point negates it)
            rhs(:, il)  = rhs(:, il)  - qpw(4,1,id_sub_face)*lr_flux(:, 1)
            sum_lambda(il) = sum_lambda(il) + max(0.0_DOUBLE, -sl)*qpw(4,1,id_sub_face)
            if (ir > 0) then
              rhs(:, ir)     = rhs(:, ir)     - qpw(4,1,id_sub_face)*lr_flux(:, 2)
              sum_lambda(ir) = sum_lambda(ir) + max(0.0_DOUBLE, sr)*qpw(4,1,id_sub_face)
            end if
            ! Other possible quadrature points to be treated with 2P flux
            if (order>=2) then
              do k = 2,n_subface_quad_points()
                wL = reconstruct(prim, grad, hess, il, qpw(1:3,k,id_sub_face), mesh%elem(il)%coord)
                if (ir > 0) then
                  wR = reconstruct(prim, grad, hess, ir, qpw(1:3,k,id_sub_face), mesh%elem(ir)%coord)
                else
                  sol_l = primit_to_conserv(wL)
                  call compute_right_state(mesh, id_sub_face, ir, sol_l, sol_r)
                  wR = conserv_to_primit(sol_r)
                end if
                call three_wave(wL, wR, norm, lr_flux, sl, sr)
                rhs(:, il)  = rhs(:, il)  - qpw(4,k,id_sub_face)*lr_flux(:, 1)
                sum_lambda(il) = sum_lambda(il) + max(0.0_DOUBLE, -sl)*qpw(4,k,id_sub_face)
                if (ir > 0) then
                  rhs(:, ir)     = rhs(:, ir)     - qpw(4,k,id_sub_face)*lr_flux(:, 2)
                  sum_lambda(ir) = sum_lambda(ir) + max(0.0_DOUBLE, sr)*qpw(4,k,id_sub_face)
                end if
              end do
            end if
          case (4)
            ! Same 2P flux is applied to all quadrature points
            wL = reconstruct(prim, grad, hess, il, qpw(1:3,1,id_sub_face), mesh%elem(il)%coord)
            if (ir > 0) then
              wR = reconstruct(prim, grad, hess, ir, qpw(1:3,1,id_sub_face), mesh%elem(ir)%coord)
            else
              sol_l = primit_to_conserv(wL)
              call compute_right_state(mesh, id_sub_face, ir, sol_l, sol_r)
              wR = conserv_to_primit(sol_r)
            end if
            call three_wave(wL, wR, norm, lr_flux, sl, sr)
            rhs(:, il)  = rhs(:, il)  - qpw(4,1,id_sub_face)*lr_flux(:, 1)
            sum_lambda(il) = sum_lambda(il) + max(0.0_DOUBLE, -sl)*qpw(4,1,id_sub_face)
            if (ir > 0) then
              rhs(:, ir)     = rhs(:, ir)     - qpw(4,1,id_sub_face)*lr_flux(:, 2)
              sum_lambda(ir) = sum_lambda(ir) + max(0.0_DOUBLE, sr)*qpw(4,1,id_sub_face)
            end if
            if (order>=2) then
              do k = 2,n_subface_quad_points()
                wL = reconstruct(prim, grad, hess, il, qpw(1:3,k,id_sub_face), mesh%elem(il)%coord)
                if (ir > 0) then
                  wR = reconstruct(prim, grad, hess, ir, qpw(1:3,k,id_sub_face), mesh%elem(ir)%coord)
                else
                  sol_l = primit_to_conserv(wL)
                  call compute_right_state(mesh, id_sub_face, ir, sol_l, sol_r)
                  wR = conserv_to_primit(sol_r)
                end if
                call three_wave(wL, wR, norm, lr_flux, sl, sr)
                rhs(:, il)  = rhs(:, il)  - qpw(4,k,id_sub_face)*lr_flux(:, 1)
                sum_lambda(il) = sum_lambda(il) + max(0.0_DOUBLE, -sl)*qpw(4,k,id_sub_face)
                if (ir > 0) then
                  rhs(:, ir)     = rhs(:, ir)     - qpw(4,k,id_sub_face)*lr_flux(:, 2)
                  sum_lambda(ir) = sum_lambda(ir) + max(0.0_DOUBLE, sr)*qpw(4,k,id_sub_face)
                end if
              end do
            end if
          case default
            ! Same 2P flux is applied to all quadrature points
            wL = reconstruct(prim, grad, hess, il, qpw(1:3,1,id_sub_face), mesh%elem(il)%coord)
            if (ir > 0) then
              wR = reconstruct(prim, grad, hess, ir, qpw(1:3,1,id_sub_face), mesh%elem(ir)%coord)
            else
              sol_l = primit_to_conserv(wL)
              call compute_right_state(mesh, id_sub_face, ir, sol_l, sol_r)
              wR = conserv_to_primit(sol_r)
            end if
            call three_wave(wL, wR, norm, lr_flux, sl, sr)
            rhs(:, il)  = rhs(:, il)  - qpw(4,1,id_sub_face)*lr_flux(:, 1)
            sum_lambda(il) = sum_lambda(il) + max(0.0_DOUBLE, -sl)*qpw(4,1,id_sub_face)
            if (ir > 0) then
              rhs(:, ir)     = rhs(:, ir)     - qpw(4,1,id_sub_face)*lr_flux(:, 2)
              sum_lambda(ir) = sum_lambda(ir) + max(0.0_DOUBLE, sr)*qpw(4,1,id_sub_face)
            end if
            if (order>=2) then
              do k = 2,n_subface_quad_points()
                wL = reconstruct(prim, grad, hess, il, qpw(1:3,k,id_sub_face), mesh%elem(il)%coord)
                if (ir > 0) then
                  wR = reconstruct(prim, grad, hess, ir, qpw(1:3,k,id_sub_face), mesh%elem(ir)%coord)
                else
                  sol_l = primit_to_conserv(wL)
                  call compute_right_state(mesh, id_sub_face, ir, sol_l, sol_r)
                  wR = conserv_to_primit(sol_r)
                end if
                call three_wave(wL, wR, norm, lr_flux, sl, sr)
                rhs(:, il)  = rhs(:, il)  - qpw(4,k,id_sub_face)*lr_flux(:, 1)
                sum_lambda(il) = sum_lambda(il) + max(0.0_DOUBLE, -sl)*qpw(4,k,id_sub_face)
                if (ir > 0) then
                  rhs(:, ir)     = rhs(:, ir)     - qpw(4,k,id_sub_face)*lr_flux(:, 2)
                  sum_lambda(ir) = sum_lambda(ir) + max(0.0_DOUBLE, sr)*qpw(4,k,id_sub_face)
                end if
              end do
            end if
        end select
      end do

      deallocate(sol_w_l, sol_w_r, lambda_l, lambda_r, weight, norm_list, xq_list)
    end do
  end subroutine subface_flux_loop

  subroutine compute_right_state(mesh, id_sub_face, re, sol_l, sol_r)
    implicit none

    type(mesh_type), intent(in) :: mesh
    integer(kind=ENTIER), intent(in) :: id_sub_face, re
    real(kind=DOUBLE), dimension(5), intent(in) :: sol_l
    real(kind=DOUBLE), dimension(5), intent(inout) :: sol_r

    integer(kind=ENTIER) :: id_face
    real(kind=DOUBLE), dimension(3) :: face_coord

    if (re > 0) then
      print*, "re > 0, bad use of compute right sate !"
      error stop
    else if (re == 0) then !Default option wall
      sol_r(:) = sol_l
      sol_r(2:4) = sol_r(2:4) &
        - 2.0_DOUBLE*dot_product(sol_r(2:4), mesh%sub_face(id_sub_face)%norm)*mesh%sub_face(id_sub_face)%norm
    else !!Boundary
      select case (bc_euler_id(-re))
      case (BC_EULER_OUTFLOWSUPERSONIC)
        sol_r = sol_l
      case (BC_EULER_FREESTREAM)
        sol_r = primit_to_conserv(bc_val(:, -re))
      case (BC_EULER_INFLOW_POND)
        sol_r = primit_to_conserv(bc_val(:, -re))
        if (dot_product(sol_r(2:4), mesh%sub_face(id_sub_face)%norm) > 0.0_DOUBLE) then
          sol_r = sol_l
        end if
      case (BC_EULER_WALL)
        sol_r(:) = sol_l
        sol_r(2:4) = sol_r(2:4) &
          - 2.0_DOUBLE*dot_product(sol_r(2:4), mesh%sub_face(id_sub_face)%norm)*mesh%sub_face(id_sub_face)%norm
      case (BC_EULER_ADHERENCE_WALL)
        sol_r(:) = sol_l
        sol_r(2:4) = 2.0_DOUBLE*sol_l(1)*bc_val(2:4, -re) - sol_l(2:4)
        sol_r(5) = sol_l(5) - 0.5_DOUBLE*sol_l(1)*norm2(sol_l(2:4)/sol_l(1))**2 &
          + 0.5_DOUBLE*sol_l(1)*norm2(sol_r(2:4)/sol_r(1))**2
      case (BC_EULER_INOUT_DOUBLE_MACH)
        id_face = mesh%sub_face(id_sub_face)%mesh_face
        face_coord = mesh%face(id_face)%coord
        if (face_coord(2) > 1.732_DOUBLE*(face_coord(1) - 0.1667_DOUBLE - 10.0_DOUBLE*t)) then
          sol_r = primit_to_conserv((/8.0_DOUBLE, 7.145_DOUBLE, -4.125_DOUBLE, 0.0_DOUBLE, 116.5_DOUBLE/))
        else
          sol_r = primit_to_conserv((/1.4_DOUBLE, 0.0_DOUBLE, 0.0_DOUBLE, 0.0_DOUBLE, 1.0_DOUBLE/))
        end if
      case (BC_EULER_DOUBLE_MACH_BOTTOM)
        id_face = mesh%sub_face(id_sub_face)%mesh_face
        face_coord = mesh%face(id_face)%coord
        if (face_coord(1) < 0.1667_DOUBLE) then
          sol_r = primit_to_conserv((/8.0_DOUBLE, 7.145_DOUBLE, -4.125_DOUBLE, 0.0_DOUBLE, 116.5_DOUBLE/))
        else
          sol_r(:) = sol_l
          sol_r(2:4) = sol_r(2:4) &
            - 2.0_DOUBLE*dot_product(sol_r(2:4), mesh%sub_face(id_sub_face)%norm)*mesh%sub_face(id_sub_face)%norm
        end if
      case default
        print *, "BC TYPE NOT RECOGNIZED !"
        error stop
      end select
    end if
  end subroutine compute_right_state

  subroutine face_flux_loop(mesh, qpw, sol, prim, grad, hess, grad_p, hess_p, rhs, sum_lambda, t)
    use ns_euler_rs_module, only: compute_lambdas_and_solve_nodal_ener_xq, multi_point_ener_silvia
    type(mesh_type), intent(in) :: mesh
    real(kind=DOUBLE), dimension(:, :, :), intent(in) :: qpw
    real(kind=DOUBLE), dimension(5, mesh%n_elems), intent(in)  :: sol, prim
    real(kind=DOUBLE), dimension(5, 3, mesh%n_elems), intent(in) :: grad
    real(kind=DOUBLE), dimension(:, :, :, :), allocatable, intent(in) :: hess
    real(kind=DOUBLE), dimension(5, 3, mesh%n_vert), intent(in) :: grad_p
    real(kind=DOUBLE), dimension(:, :, :, :), allocatable, intent(in) :: hess_p
    real(kind=DOUBLE), dimension(5, mesh%n_elems), intent(inout) :: rhs
    real(kind=DOUBLE), dimension(mesh%n_elems),    intent(inout) :: sum_lambda
    real(kind=DOUBLE), intent(in) :: t

    integer(kind=ENTIER) :: iface, il, ir, n_qpts, q, j, k, m, ng, iv, iq, isf, id_sub_face
    real(kind=DOUBLE), dimension(3) :: norm, xface
    real(kind=DOUBLE), dimension(5) :: wL, wR, sol_l, sol_r
    real(kind=DOUBLE), dimension(5,2) :: lr_flux
    real(kind=DOUBLE) :: sl, sr
    logical :: is_zface
    real(kind=DOUBLE), allocatable :: wl_node(:,:), wr_node(:,:), lam_l(:), lam_r(:), wt(:), norms(:,:), xqs(:,:)
    integer(kind=ENTIER), allocatable :: face_ids(:)
    real(kind=DOUBLE), allocatable :: nodal_lam_l(:,:), nodal_lam_r(:,:), nodal_vn(:,:), nodal_e(:,:)
    real(kind=DOUBLE) :: vnode(3), enode, grade(3), hesse(3,3), gv(3,3), hv(3,3,3), vn
    real(kind=DOUBLE) :: dx(3), face_weight
    real(kind=DOUBLE) :: uavg(5), vavg(3), rhoavg, volsum, el, er
    ! States reconstructed in the nodal loop, reused by the face loop (same points)
    real(kind=DOUBLE), allocatable :: wl_cache(:,:,:), wr_cache(:,:,:)
    logical, allocatable :: have_cache(:,:)

    allocate(wl_cache(5,4,mesh%n_faces), wr_cache(5,4,mesh%n_faces), have_cache(4,mesh%n_faces))
    have_cache = .false.
    allocate(nodal_lam_l(4,mesh%n_faces), nodal_lam_r(4,mesh%n_faces))
    allocate(nodal_vn(4,mesh%n_faces), nodal_e(4,mesh%n_faces))
    nodal_lam_l = 0.0_DOUBLE; nodal_lam_r = 0.0_DOUBLE
    nodal_vn = 0.0_DOUBLE; nodal_e = 0.0_DOUBLE

    if (scheme_id == SCHEME_MULTI_POINT) then
      do iv = 1, mesh%n_vert
        ng = 0
        do j = 1, mesh%vert(iv)%n_faces_neigh
          iface = mesh%vert(iv)%face_neigh(j)
          if (mesh%face(iface)%n_vert /= 4 .and. mesh%face(iface)%n_vert /= 3) cycle
          norm = mesh%face(iface)%norm
          if (boundary_2d .and. abs(norm(3)) > 1.0e-6_DOUBLE) cycle
          ng = ng + 1
        end do
        if (ng <= 0) cycle
        allocate(face_ids(ng))
        k = 0
        do j = 1, mesh%vert(iv)%n_faces_neigh
          iface = mesh%vert(iv)%face_neigh(j)
          if (mesh%face(iface)%n_vert /= 4 .and. mesh%face(iface)%n_vert /= 3) cycle
          norm = mesh%face(iface)%norm
          if (boundary_2d .and. abs(norm(3)) > 1.0e-6_DOUBLE) cycle
          k = k + 1
          face_ids(k) = iface
        end do
        allocate(wl_node(5,ng), wr_node(5,ng), lam_l(ng), lam_r(ng), wt(ng), norms(3,ng), xqs(3,ng))
        do j = 1, ng
          iface = face_ids(j)
          il = mesh%face(iface)%left_neigh; ir = mesh%face(iface)%right_neigh
          do k = 1, mesh%face(iface)%n_vert
            if (mesh%face(iface)%vert(k) == iv) exit
          end do
          if (order == 1) then
            iq = 1
          else if (subface_quadrature_id == SUBFACE_QUAD_SIMPSON .or. mesh%face(iface)%n_vert == 3) then
            iq = k
          else
            select case (k)
            case (1); iq = 1
            case (2); iq = 3
            case (3); iq = 4
            case default; iq = 2
            end select
          end if
          if (order == 1) then
            ! The first-order MP state belongs to this mesh vertex. Use an
            ! equal-weight four-corner quadrature for the whole face.
            id_sub_face = 0
            do isf = 1, mesh%face(iface)%n_sub_faces
              if (mesh%sub_face(mesh%face(iface)%sub_face(isf))%mesh_vert == iv) then
                id_sub_face = mesh%face(iface)%sub_face(isf)
                exit
              end if
            end do
            if (id_sub_face == 0) error stop "face has no subface for one of its vertices"
            xqs(:,j) = mesh%vert(iv)%coord
            wt(j) = mesh%face(iface)%area / real(mesh%face(iface)%n_vert, DOUBLE)
          else
            xqs(:,j) = qpw(1:3,iq,iface)
            wt(j) = qpw(4,iq,iface)
          end if
          norms(:,j) = mesh%face(iface)%norm
          wl_node(:,j) = reconstruct(prim,grad,hess,il,xqs(:,j),mesh%elem(il)%coord)
          if (ir > 0) then
            wr_node(:,j) = reconstruct(prim,grad,hess,ir,xqs(:,j),mesh%elem(ir)%coord)
          else
            id_sub_face = mesh%face(iface)%sub_face(1)
            sol_l = primit_to_conserv(wl_node(:,j))
            call compute_right_state(mesh,id_sub_face,ir,sol_l,sol_r)
            wr_node(:,j) = conserv_to_primit(sol_r)
          end if
          isf = merge(k, iq, order == 1)
          wl_cache(:,isf,iface) = wl_node(:,j); wr_cache(:,isf,iface) = wr_node(:,j)
          have_cache(isf,iface) = .true.
          lam_l(j) = 0.0_DOUBLE; lam_r(j) = 0.0_DOUBLE
        end do
        gv = 0.0_DOUBLE; hv = 0.0_DOUBLE; grade = 0.0_DOUBLE; hesse = 0.0_DOUBLE
        if (order == 2) then
          gv = grad_p(2:4,:,iv)
        else if (order >= 3) then
          uavg = 0.0_DOUBLE; volsum = 0.0_DOUBLE
          do j = 1, mesh%vert(iv)%n_elems_neigh
            il = mesh%vert(iv)%elem_neigh(j)
            if (mp_node_2exact .and. allocated(hess)) then
              dx = mesh%vert(iv)%coord - mesh%elem(il)%coord
              sol_l = prim(:,il) + matmul(grad(:,:,il), dx)
              do k = 1, 3
                do m = 1, 3
                  sol_l = sol_l + 0.5_DOUBLE*hess(:,k,m,il)*(dx(k)*dx(m) - cell_moment(k,m,il))
                end do
              end do
              uavg = uavg + mesh%elem(il)%volume * sol_l
            else
              uavg = uavg + mesh%elem(il)%volume * sol(:,il)
            end if
            volsum = volsum + mesh%elem(il)%volume
          end do
          if (volsum > 0.0_DOUBLE) then
            uavg = uavg / volsum
            rhoavg = max(uavg(1),tiny(1.0_DOUBLE))
            vavg = uavg(2:4) / rhoavg
            do j = 1, 3
              gv(:,j) = (grad_p(2:4,j,iv) - vavg*grad_p(1,j,iv)) / rhoavg
              grade(j) = (grad_p(5,j,iv) - (uavg(5)/rhoavg)*grad_p(1,j,iv)) / rhoavg
            end do
            do j = 1, 3
              do k = 1, 3
                hv(:,j,k) = (hess_p(2:4,j,k,iv) - vavg*hess_p(1,j,k,iv) &
                  - gv(:,j)*grad_p(1,k,iv) - gv(:,k)*grad_p(1,j,iv)) / rhoavg
                hesse(j,k) = (hess_p(5,j,k,iv) - (uavg(5)/rhoavg)*hess_p(1,j,k,iv) &
                  - grade(j)*grad_p(1,k,iv) - grade(k)*grad_p(1,j,iv)) / rhoavg
              end do
            end do
          end if
        end if
        if (order == 2) then
          grade = 0.0_DOUBLE
          do j = 1, ng
            iface = face_ids(j)
            il = mesh%face(iface)%left_neigh
            ir = mesh%face(iface)%right_neigh
            sol_l = sol(:,il)
            if (ir > 0) then
              sol_r = sol(:,ir)
            else
              id_sub_face = mesh%face(iface)%sub_face(1)
              call compute_right_state(mesh,id_sub_face,ir,sol_l,sol_r)
            end if
            el = sol_l(5) / max(sol_l(1),tiny(1.0_DOUBLE))
            er = sol_r(5) / max(sol_r(1),tiny(1.0_DOUBLE))
            grade = grade + wt(j) * (er - el) * norms(:,j)
          end do
          if (mesh%vert(iv)%volume > 0.0_DOUBLE) grade = grade / mesh%vert(iv)%volume
        end if
        if (mp_wall_vertex_normal) then
          ! Wall faces of this vertex constrain only the vertex wall normal (circle normal on a
          ! curved wall), not each chord normal: no spurious tangential penalty.
          block
            logical :: isw(ng)
            real(kind=DOUBLE) :: nv(3), normv(3,ng)
            nv = 0.0_DOUBLE
            do j = 1, ng
              ir = mesh%face(face_ids(j))%right_neigh
              isw(j) = ir == 0
              if (ir < 0) isw(j) = bc_euler_id(-ir) == BC_EULER_WALL
              if (isw(j)) nv = nv + wt(j)*norms(:,j)
            end do
            normv = norms
            if (any(isw) .and. norm2(nv) > 0.0_DOUBLE) then
              nv = nv / norm2(nv)
              do j = 1, ng
                if (isw(j)) normv(:,j) = nv
              end do
            end if
            call silvia_solve_nodal_velocity_xq(ng,wt,normv,lam_l,lam_r,wl_node,wr_node, &
              vnode,gv,hv,xqs,mesh%vert(iv)%coord,isw)
          end block
        else
          call silvia_solve_nodal_velocity_xq(ng,wt,norms,lam_l,lam_r,wl_node,wr_node, &
            vnode,gv,hv,xqs,mesh%vert(iv)%coord)
        end if
        do j = 1, ng
          iface = face_ids(j)
          do k = 1, mesh%face(iface)%n_vert
            if (mesh%face(iface)%vert(k) == iv) exit
          end do
          if (order == 1) then
            iq = k
          else if (subface_quadrature_id == SUBFACE_QUAD_SIMPSON .or. mesh%face(iface)%n_vert == 3) then
            iq = k
          else
            select case (k)
            case (1); iq = 1
            case (2); iq = 3
            case (3); iq = 4
            case default; iq = 2
            end select
          end if
          nodal_lam_l(iq,iface) = lam_l(j); nodal_lam_r(iq,iface) = lam_r(j)
          dx = xqs(:,j) - mesh%vert(iv)%coord
          block
            integer(kind=ENTIER) :: a, b
            real(kind=DOUBLE) :: vq(3)
            vq = vnode + matmul(gv,dx)
            do a = 1, 3
              do b = 1, 3
                vq = vq + 0.5_DOUBLE*hv(:,a,b)*dx(a)*dx(b)
              end do
            end do
            nodal_vn(iq,iface) = dot_product(vq,mesh%face(iface)%norm)
          end block
          if (mp_v_face) then  ! DIAG temporaire : vitesse etoile locale a la face
            block
              real(kind=DOUBLE) :: vl, vr
              vl = dot_product(wl_node(2:4,j), mesh%face(iface)%norm); vr = dot_product(wr_node(2:4,j), mesh%face(iface)%norm)
              nodal_vn(iq,iface) = (lam_l(j)*vl + lam_r(j)*vr - (wr_node(5,j) - wl_node(5,j))) / (lam_l(j) + lam_r(j))
            end block
          end if
          nodal_e(iq,iface) = 0.0_DOUBLE
        end do
        do j = 1, ng
          iface = face_ids(j)
          ir = mesh%face(iface)%right_neigh
          if (ir == 0) then
            wt(j) = 0.5_DOUBLE * wt(j)
          else if (ir < 0) then
            if (bc_euler_id(-ir) == BC_EULER_WALL) wt(j) = 0.5_DOUBLE * wt(j)
          end if
        end do
        call compute_lambdas_and_solve_nodal_ener_xq(ng,wt,norms,lam_l,lam_r,wl_node,wr_node, &
          enode,grade,hesse,xqs,mesh%vert(iv)%coord)
        do j = 1, ng
          iface = face_ids(j)
          do k = 1, mesh%face(iface)%n_vert
            if (mesh%face(iface)%vert(k) == iv) exit
          end do
          if (order == 1) then
            iq = k
          else if (subface_quadrature_id == SUBFACE_QUAD_SIMPSON .or. mesh%face(iface)%n_vert == 3) then
            iq = k
          else
            select case (k)
            case (1); iq = 1
            case (2); iq = 3
            case (3); iq = 4
            case default; iq = 2
            end select
          end if
          dx = xqs(:,j) - mesh%vert(iv)%coord
          nodal_e(iq,iface) = enode + dot_product(grade,dx)
          do k = 1, 3
            do m = 1, 3
              nodal_e(iq,iface) = nodal_e(iq,iface) &
                + 0.5_DOUBLE*hesse(k,m)*dx(k)*dx(m)
            end do
          end do
          if (mp_e_face) then  ! DIAG temporaire : energie etoile locale a la face
            block
              real(kind=DOUBLE) :: sl5(5), sr5(5), vl, vr
              sl5 = primit_to_conserv(wl_node(:,j)); sr5 = primit_to_conserv(wr_node(:,j))
              vl = dot_product(wl_node(2:4,j), mesh%face(iface)%norm); vr = dot_product(wr_node(2:4,j), mesh%face(iface)%norm)
              nodal_e(iq,iface) = (lam_l(j)*sl5(5)/sl5(1) + lam_r(j)*sr5(5)/sr5(1) &
                - (wr_node(5,j)*vr - wl_node(5,j)*vl)) / (lam_l(j) + lam_r(j))
            end block
          end if
        end do
        deallocate(wl_node,wr_node,lam_l,lam_r,wt,norms,xqs,face_ids)
      end do
    end if

    do iface = 1, mesh%n_faces
      il   = mesh%face(iface)%left_neigh
      ir   = mesh%face(iface)%right_neigh
      norm = mesh%face(iface)%norm

      ! Skip ghost-owned faces
      if (mesh%elem(il)%is_ghost) cycle

      ! Quadrilateral and triangular faces; z caps of an extruded 2D mesh are skipped below.
      if (mesh%face(iface)%n_vert /= 4 .and. mesh%face(iface)%n_vert /= 3) cycle

      ! For z-faces on 2D-extruded meshes the solution has no z-variation.
      is_zface = boundary_2d .and. abs(abs(norm(3)) - 1.0_DOUBLE) < 1.0e-6_DOUBLE
      if (order < 2) then
        n_qpts = 1
      else if (mesh%face(iface)%n_vert == 3) then
        n_qpts = 3
      else if (subface_quadrature_id == SUBFACE_QUAD_SIMPSON) then
        n_qpts = 9
      else
        n_qpts = 4
      end if

      ! For z-faces in 2D mode: zero net physics, skip entirely
      if (is_zface) then
        cycle
      end if

      ! Multi-point is a vertex flux. At first order the full-face rule has
      ! only a centre point, so assemble its four vertex contributions with
      ! an equal-weight face quadrature and the corresponding nodal states.
      if (scheme_id == SCHEME_MULTI_POINT .and. order == 1) then
        do k = 1, mesh%face(iface)%n_vert
          iv = mesh%face(iface)%vert(k)
          id_sub_face = 0
          do isf = 1, mesh%face(iface)%n_sub_faces
            if (mesh%sub_face(mesh%face(iface)%sub_face(isf))%mesh_vert == iv) then
              id_sub_face = mesh%face(iface)%sub_face(isf)
              exit
            end if
          end do
          if (id_sub_face == 0) error stop "face has no subface for one of its vertices"
          face_weight = mesh%face(iface)%area / real(mesh%face(iface)%n_vert, DOUBLE)

          xface = mesh%vert(iv)%coord
          if (have_cache(k,iface)) then
            wL = wl_cache(:,k,iface); wR = wr_cache(:,k,iface)
          else
            wL = reconstruct(prim, grad, hess, il, xface, mesh%elem(il)%coord)
            if (ir > 0) then
              wR = reconstruct(prim, grad, hess, ir, xface, mesh%elem(ir)%coord)
            else
              sol_l = primit_to_conserv(wL)
              call compute_right_state(mesh, id_sub_face, ir, sol_l, sol_r)
              wR = conserv_to_primit(sol_r)
            end if
          end if

          vn = nodal_vn(k,iface)
          if (ir == 0) then
            vn = 0.0_DOUBLE
          else if (ir < 0) then
            if (bc_euler_id(-ir) == BC_EULER_WALL) vn = 0.0_DOUBLE
          end if
          call multi_point_ener_silvia(wL,wR,norm,lr_flux,vn,nodal_e(k,iface), &
            nodal_lam_l(k,iface),nodal_lam_r(k,iface),sl,sr)
          rhs(:, il) = rhs(:, il) - face_weight*lr_flux(:,1)
          sum_lambda(il) = sum_lambda(il) + max(0.0_DOUBLE,-sl)*face_weight
          if (ir > 0) then
            rhs(:, ir) = rhs(:, ir) - face_weight*lr_flux(:,2)
            sum_lambda(ir) = sum_lambda(ir) + max(0.0_DOUBLE,sr)*face_weight
          end if
        end do
        cycle
      end if

      do q = 1, n_qpts
        xface = qpw(1:3, q, iface)

        if (q <= 4 .and. scheme_id == SCHEME_MULTI_POINT) then
          if (have_cache(q,iface)) then
            wL = wl_cache(:,q,iface); wR = wr_cache(:,q,iface)
          else
            error stop "face_flux_loop: quadrature point missed by the nodal loop"
          end if
        else
          wL = reconstruct(prim, grad, hess, il, xface, mesh%elem(il)%coord)
          if (ir > 0) then
            wR = reconstruct(prim, grad, hess, ir, xface, mesh%elem(ir)%coord)
          else
            ! Boundary: reconstruct left then apply BC
            id_sub_face = mesh%face(iface)%sub_face(1)
            sol_l = primit_to_conserv(wL)
            call compute_right_state(mesh, id_sub_face, ir, sol_l, sol_r)
            wR = conserv_to_primit(sol_r)
          end if
        end if
        if (scheme_id == SCHEME_MULTI_POINT .and. order >= 2 .and. &
            (subface_quadrature_id == SUBFACE_QUAD_GAUSS2 .or. q <= 4)) then
          vn = nodal_vn(q,iface)
          if (ir == 0) then
            vn = 0.0_DOUBLE
          else if (ir < 0) then
            if (bc_euler_id(-ir) == BC_EULER_WALL) vn = 0.0_DOUBLE
          end if
          call multi_point_ener_silvia(wL,wR,norm,lr_flux,vn,nodal_e(q,iface), &
            nodal_lam_l(q,iface),nodal_lam_r(q,iface),sl,sr)
        else
          call three_wave(wL, wR, norm, lr_flux, sl, sr)
        end if
        rhs(:, il)  = rhs(:, il)  - lr_flux(:, 1) * qpw(4, q, iface)
        sum_lambda(il) = sum_lambda(il) + max(0.0_DOUBLE, -sl)*qpw(4, q, iface)
        if (ir > 0) then
          rhs(:, ir)     = rhs(:, ir)     - lr_flux(:, 2)*qpw(4, q, iface)
          sum_lambda(ir) = sum_lambda(ir) + max(0.0_DOUBLE, sr)*qpw(4, q, iface)
        end if
      end do

    end do
    deallocate(nodal_lam_l,nodal_lam_r,nodal_vn,nodal_e,wl_cache,wr_cache,have_cache)
  end subroutine face_flux_loop

  pure function euler_flux(w, n) result(F)
    real(kind=DOUBLE), dimension(5), intent(in) :: w
    real(kind=DOUBLE), dimension(3), intent(in) :: n
    real(kind=DOUBLE), dimension(5) :: F
    real(kind=DOUBLE) :: vn, rho, p, e

    rho = w(1); p = w(5)
    vn  = w(2)*n(1) + w(3)*n(2) + w(4)*n(3)
    e   = p / ((gamma - 1.0_DOUBLE) * rho) + 0.5_DOUBLE*(w(2)**2+w(3)**2+w(4)**2)

    F(1) = rho * vn
    F(2) = rho * w(2) * vn + p * n(1)
    F(3) = rho * w(3) * vn + p * n(2)
    F(4) = rho * w(4) * vn + p * n(3)
    F(5) = rho * e * vn + p * vn
  end function euler_flux

  ! Rusanov (local Lax-Friedrichs) numerical flux per unit area
  pure function rusanov(wL, wR, n) result(F)
    real(kind=DOUBLE), dimension(5), intent(in) :: wL, wR
    real(kind=DOUBLE), dimension(3), intent(in) :: n
    real(kind=DOUBLE), dimension(5) :: F
    real(kind=DOUBLE) :: lam, vnL, vnR

    vnL = wL(2)*n(1) + wL(3)*n(2) + wL(4)*n(3)
    vnR = wR(2)*n(1) + wR(3)*n(2) + wR(4)*n(3)
    lam = max(abs(vnL) + cs(wL), abs(vnR) + cs(wR))

    F = 0.5_DOUBLE * (euler_flux(wL, n) + euler_flux(wR, n)) &
      - 0.5_DOUBLE * lam * (primit_to_conserv(wR) - primit_to_conserv(wL))
  end function rusanov

  pure function two_wave(wL, wR, n) result(F)
    real(kind=DOUBLE), dimension(5), intent(in) :: wL, wR
    real(kind=DOUBLE), dimension(3), intent(in) :: n
    real(kind=DOUBLE), dimension(5) :: F

    real(kind=DOUBLE), dimension(5) :: uL, uR, fL, fR, u_star
    real(kind=DOUBLE) :: rhoL, rhoR, vnL, vnR, pL, pR, aL, aR
    real(kind=DOUBLE) :: lambdaL, lambdaR, sL_wave, sR_wave

    rhoL = wL(1); vnL = dot_product(wL(2:4), n); pL = wL(5)
    aL = cs(wL); uL = primit_to_conserv(wL)

    rhoR = wR(1); vnR = dot_product(wR(2:4), n); pR = wR(5)
    aR = cs(wR); uR = primit_to_conserv(wR)

    fL(1)   = vnL*uL(1)
    fL(2:4) = vnL*uL(2:4) + pL*n
    fL(5)   = (uL(5) + pL)*vnL

    fR(1)   = vnR*uR(1)
    fR(2:4) = vnR*uR(2:4) + pR*n
    fR(5)   = (uR(5) + pR)*vnR

    lambdaL = max(aL*rhoL, sqrt(rhoL*max(0.0_DOUBLE, pR - pL)), -rhoL*(vnR - vnL))
    lambdaR = max(aR*rhoR, sqrt(rhoR*max(0.0_DOUBLE, pL - pR)), -rhoR*(vnR - vnL))

    sL_wave = vnL - lambdaL/rhoL
    sR_wave = vnR + lambdaR/rhoR

    u_star = (sR_wave*uR - sL_wave*uL - (fR - fL)) / (sR_wave - sL_wave)

    F = 0.5_DOUBLE*(fL + fR) - 0.5_DOUBLE*( &
      abs(sL_wave)*(u_star - uL) + abs(sR_wave)*(uR - u_star))
  end function two_wave

  subroutine three_wave(sol_w_l, sol_w_r, n, lr_flux, sl, sr)
    implicit none

    real(kind=DOUBLE), dimension(5), intent(in) :: sol_w_l, sol_w_r
    real(kind=DOUBLE), dimension(3), intent(in) :: n
    real(kind=DOUBLE), dimension(5) :: sol_l, sol_r
    real(kind=DOUBLE), dimension(5, 2), intent(inout) :: lr_flux
    real(kind=DOUBLE), intent(inout) :: sl, sr

    real(kind=DOUBLE) :: rhol, rhor, vn_l, vn_r
    real(kind=DOUBLE) :: pl, pr, rhol_et, rhor_et
    real(kind=DOUBLE) :: v_et, el, er, al, ar
    real(kind=DOUBLE) :: v_bar, pl_bar, pr_bar
    real(kind=DOUBLE) :: lambda_l, lambda_r
    real(kind=DOUBLE), dimension(5) :: fl, fr, sol_l_et, sol_r_et

    rhol = sol_w_l(1)
    vn_l = dot_product(sol_w_l(2:4), n)
    pl = sol_w_l(5)
    sol_l = primit_to_conserv(sol_w_l)
    el = sol_l(5)/rhol
    al = sound_speed_w(sol_w_l)

    rhor = sol_w_r(1)
    vn_r = dot_product(sol_w_r(2:4), n)
    pr = sol_w_r(5)
    sol_r = primit_to_conserv(sol_w_r)
    er = sol_r(5)/rhor
    ar = sound_speed_w(sol_w_r)

    fl(1)   = vn_l*sol_l(1)
    fl(2:4) = vn_l*sol_l(2:4) + pl*n
    fl(5)   = (sol_l(5) + pl)*vn_l

    fr(1)   = vn_r*sol_r(1)
    fr(2:4) = vn_r*sol_r(2:4) + pr*n
    fr(5)   = (sol_r(5) + pr)*vn_r

    lambda_l = max(al*rhol, sqrt(rhol*max(0.0_DOUBLE, pr - pl)), -rhol*(vn_r - vn_l))
    lambda_r = max(ar*rhor, sqrt(rhor*max(0.0_DOUBLE, pl - pr)), -rhor*(vn_r - vn_l))
    v_bar = (lambda_l*vn_l + lambda_r*vn_r - (pr - pl))/(lambda_r + lambda_l)
    v_et = v_bar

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

    lr_flux(:, 1) = 0.5_DOUBLE*(fl + fr) - 0.5_DOUBLE* &
      (abs(sl)*(sol_l_et - sol_l) + &
      abs(v_et)*(sol_r_et - sol_l_et) + &
      abs(sr)*(sol_r - sol_r_et))

    lr_flux(:, 2) = -lr_flux(:, 1)
end subroutine three_wave

  ! Sound speed from primitive state
  pure function cs(w) result(c)
    real(kind=DOUBLE), dimension(5), intent(in) :: w
    real(kind=DOUBLE) :: c
    c = sqrt(max(gamma * w(5) / max(w(1), 1.0e-16_DOUBLE), 0.0_DOUBLE))
  end function cs

  ! Copy of ns_euler_rs_module's solve, with sym3_pinv instead of a LAPACK SVD.
  subroutine silvia_solve_nodal_velocity_xq(ng, weight, norm, &
      lambda_l, lambda_r, sol_w_l, sol_w_r, v_node, gradv_node, hessv_node, xq, xp, wall_face)
    use linear_solver_module, only: tensor_product_3
    implicit none
    ! wall faces: v_bar = 0 (normal velocity of the wall), whatever the normal used
    logical, dimension(:), intent(in), optional :: wall_face

    integer(kind=ENTIER), intent(in) :: ng
    real(kind=DOUBLE), dimension(ng), intent(in) :: weight
    real(kind=DOUBLE), dimension(ng), intent(inout) :: lambda_l, lambda_r
    real(kind=DOUBLE), dimension(5, ng), intent(in) :: sol_w_l, sol_w_r
    real(kind=DOUBLE), dimension(3, ng), intent(in) :: norm
    real(kind=DOUBLE), dimension(3,3), intent(in) :: gradv_node
    real(kind=DOUBLE), dimension(3,3,3), intent(in) :: hessv_node
    real(kind=DOUBLE), dimension(3), intent(inout) :: v_node
    real(kind=DOUBLE), dimension(3, ng), intent(in) :: xq
    real(kind=DOUBLE), dimension(3), intent(in) :: xp

    integer(kind=ENTIER) :: iter, j
    real(kind=DOUBLE) :: rhol, vn_l, pl, al
    real(kind=DOUBLE) :: rhor, vn_r, pr, ar
    real(kind=DOUBLE) :: v_bar, vn_star
    real(kind=DOUBLE), dimension(3) :: rhs, gradv_dx, dx
    real(kind=DOUBLE) :: v_bar_xq
    real(kind=DOUBLE), dimension(3, 3) :: mat

    !Init lambdas with two-point positivity conditions 
    !and Duckowitz correction
    mat(:, :) = 0.0_DOUBLE
    rhs(:) = 0.0_DOUBLE
    do j=1, ng
      rhol = sol_w_l(1, j)
      vn_l = dot_product(sol_w_l(2:4, j), norm(:, j))
      pl = sol_w_l(5, j)
      al = sound_speed_w(sol_w_l(:, j))

      rhor = sol_w_r(1, j)
      vn_r = dot_product(sol_w_r(2:4, j), norm(:, j))
      pr = sol_w_r(5, j)
      ar = sound_speed_w(sol_w_r(:, j))

      lambda_l(j) = max(al*rhol, &
        sqrt(rhol*max(0.0_DOUBLE, pr - pl)), &
        -rhol*(vn_r - vn_l))
      lambda_r(j) = max(ar*rhor, &
        sqrt(rhor*max(0.0_DOUBLE, pl - pr)), &
        -rhor*(vn_r - vn_l))
      v_bar = (lambda_l(j)*vn_l + lambda_r(j)*vn_r - (pr - pl))&
        /(lambda_r(j) + lambda_l(j))

      !Duckowitz correction
      lambda_l(j) = max(lambda_l(j), al*rhol*(1.0_DOUBLE &
        + 1.5_DOUBLE*max(0.0_DOUBLE, -(v_bar - vn_l)/al)))
      lambda_r(j) = max(lambda_r(j), ar*rhor*(1.0_DOUBLE &
        + 1.5_DOUBLE*max(0.0_DOUBLE, (v_bar - vn_r)/ar)))
      v_bar = (lambda_l(j)*vn_l + lambda_r(j)*vn_r - (pr - pl))&
        /(lambda_r(j) + lambda_l(j))
      if (present(wall_face)) then
        if (wall_face(j)) v_bar = 0.0_DOUBLE
      end if

      mat = mat + weight(j)*(lambda_r(j)+lambda_l(j))&
        *tensor_product_3(norm(:, j), norm(:, j))
      dx = xq(:, j) - xp
      gradv_dx = matmul(gradv_node, dx)
      block
        integer(kind=ENTIER) :: k, m
        do k = 1, 3
          do m = 1, 3
            gradv_dx = gradv_dx + 0.5_DOUBLE*hessv_node(:, k, m)*dx(k)*dx(m)
          end do
        end do
      end block
      v_bar_xq = v_bar - dot_product(norm(:, j), gradv_dx)
      rhs = rhs + weight(j)*(lambda_r(j)+lambda_l(j))&
        *v_bar_xq*norm(:, j)
    end do
    call sym3_pinv(mat)
    v_node = matmul(mat, rhs)

    iter = 0
    do while (iter < 4)
      iter = iter + 1

      mat(:, :) = 0.0_DOUBLE
      rhs(:) = 0.0_DOUBLE
      do j = 1, ng
        rhol = sol_w_l(1, j)
        vn_l = dot_product(sol_w_l(2:4, j), norm(:, j))
        pl = sol_w_l(5, j)
        al = sound_speed_w(sol_w_l(:, j))

        rhor = sol_w_r(1, j)
        vn_r = dot_product(sol_w_r(2:4, j), norm(:, j))
        pr = sol_w_r(5, j)
        ar = sound_speed_w(sol_w_r(:, j))

        dx = xq(:, j) - xp
        gradv_dx = matmul(gradv_node, dx)
        block
          integer(kind=ENTIER) :: k, m
          do k = 1, 3
            do m = 1, 3
              gradv_dx = gradv_dx + 0.5_DOUBLE*hessv_node(:, k, m)*dx(k)*dx(m)
            end do
          end do
        end block
        vn_star = dot_product(v_node + gradv_dx, norm(:, j))

        lambda_l(j) = max(lambda_l(j), al*rhol*(1.0_DOUBLE &
          + 1.5_DOUBLE*max(0.0_DOUBLE, -(vn_star - vn_l)/al)))
        lambda_r(j) = max(lambda_r(j), ar*rhor*(1.0_DOUBLE &
          + 1.5_DOUBLE*max(0.0_DOUBLE, (vn_star - vn_r)/ar)))
        v_bar = (lambda_l(j)*vn_l + lambda_r(j)*vn_r - (pr - pl)) &
          /(lambda_r(j) + lambda_l(j))
        if (present(wall_face)) then
          if (wall_face(j)) v_bar = 0.0_DOUBLE
        end if

        mat = mat + weight(j)*(lambda_r(j)+lambda_l(j))&
          *tensor_product_3(norm(:, j), norm(:, j))
        v_bar_xq = v_bar - dot_product(norm(:, j), gradv_dx)
        rhs = rhs + weight(j)*(lambda_r(j)+lambda_l(j))&
          *v_bar_xq*norm(:, j)
      end do
      call sym3_pinv(mat)
      v_node = matmul(mat, rhs)

    end do
  end subroutine silvia_solve_nodal_velocity_xq

  ! Pseudo-inverse of a symmetric PSD 3x3 (sum of lambda n n^T): cofactors, the xy block
  ! when the z row vanishes (extruded 2D), LAPACK SVD otherwise.
  subroutine sym3_pinv(a)
    use linear_solver_module, only: pseudo_inverse_inplace_lapack
    real(kind=DOUBLE), intent(inout) :: a(3,3)
    real(kind=DOUBLE) :: c(3,3), det, tr
    tr = a(1,1) + a(2,2) + a(3,3)
    if (tr <= 0.0_DOUBLE) then
      a = 0.0_DOUBLE; return
    end if
    if (maxval(abs(a(3,:))) <= 1.0e-12_DOUBLE*tr) then
      det = a(1,1)*a(2,2) - a(1,2)*a(2,1)
      if (det > 1.0e-10_DOUBLE*tr*tr) then
        c = 0.0_DOUBLE
        c(1,1) = a(2,2)/det; c(2,2) = a(1,1)/det
        c(1,2) = -a(1,2)/det; c(2,1) = -a(2,1)/det
        a = c; return
      end if
    else
      c(1,1) = a(2,2)*a(3,3) - a(2,3)*a(3,2)
      c(1,2) = a(1,3)*a(3,2) - a(1,2)*a(3,3)
      c(1,3) = a(1,2)*a(2,3) - a(1,3)*a(2,2)
      c(2,1) = a(2,3)*a(3,1) - a(2,1)*a(3,3)
      c(2,2) = a(1,1)*a(3,3) - a(1,3)*a(3,1)
      c(2,3) = a(1,3)*a(2,1) - a(1,1)*a(2,3)
      c(3,1) = a(2,1)*a(3,2) - a(2,2)*a(3,1)
      c(3,2) = a(1,2)*a(3,1) - a(1,1)*a(3,2)
      c(3,3) = a(1,1)*a(2,2) - a(1,2)*a(2,1)
      det = a(1,1)*c(1,1) + a(1,2)*c(2,1) + a(1,3)*c(3,1)
      if (det > 1.0e-10_DOUBLE*tr**3) then
        a = c/det; return
      end if
    end if
    call pseudo_inverse_inplace_lapack(3_ENTIER, a)
  end subroutine sym3_pinv

  pure function sound_speed_w(w) result(a)
    implicit none

    real(kind=DOUBLE), dimension(5), intent(in) :: w
    real(kind=DOUBLE) :: a

    a = sqrt(gamma*w(5)/w(1))
  end function sound_speed_w

  subroutine print_bcs
    implicit none
    
    type(mesh_type) :: mesh
    integer(kind=ENTIER) :: i, le, re, i_bc

    do i=1, mesh%n_faces
    le = mesh%face(i)%left_neigh
    re = mesh%face(i)%right_neigh
      if(re <= 0) then
        if(re < 0) then
          print*, "boundary ", i, -re, trim(adjustl(bc_name(-re))), trim(adjustl(bc_type(-re)))
        end if
      end if
    end do
  end subroutine print_bcs

  subroutine count_elems(mesh,n_elems_loc,n_elems_ghost)
    implicit none
    
    type(mesh_type), intent(in) :: mesh
    integer(kind=ENTIER), intent(inout) :: n_elems_loc,n_elems_ghost
    integer(kind=ENTIER) :: i

    n_elems_loc=0
    n_elems_ghost=0
    do i=1,mesh%n_elems
      if (mesh%elem(i)%is_ghost) then
        n_elems_ghost=n_elems_ghost+1
        cycle
      end if
      n_elems_loc=n_elems_loc+1
    end do
  end subroutine count_elems

  ! Polynomial reconstruction at point xq from cell i.
  ! At order 3 the polynomial is in conservative variables, whose cell
  ! average is the finite-volume unknown. It is converted to primitives only
  ! after evaluating the polynomial at the requested point.
  function reconstruct(prim, grad, hess, i, xq, xc) result(w)
    real(kind=DOUBLE), dimension(:, :),          intent(in) :: prim    ! primitive for order 2; conservative for order 3
    real(kind=DOUBLE), dimension(:, :, :),       intent(in) :: grad    ! (5, 3, n_elems)
    real(kind=DOUBLE), dimension(:, :, :, :), allocatable, intent(in) :: hess
    integer(kind=ENTIER), intent(in) :: i
    real(kind=DOUBLE), dimension(3), intent(in) :: xq, xc
    real(kind=DOUBLE), dimension(5) :: w

    real(kind=DOUBLE), dimension(3) :: dx
    real(kind=DOUBLE), dimension(5) :: w_try
    real(kind=DOUBLE), dimension(5) :: var_try
    integer(kind=ENTIER) :: j, k

    dx = xq - xc
    if (order >= 3) then
      w = conserv_to_primit(prim(:, i))
    else
      w = prim(:, i)
    end if

    if (order >= 2) then
      if (order >= 3) then
        var_try = prim(:, i) + matmul(grad(:, :, i), dx)
        w_try = 0.0_DOUBLE
        if (var_try(1) > 1.0e-12_DOUBLE) w_try = conserv_to_primit(var_try)
      else
        w_try = w + matmul(grad(:, :, i), dx)
      end if
      if (physical_state(w_try, w)) w = w_try
    end if

    if (order >= 3 .and. allocated(hess)) then
      if (.not. allocated(cell_moment)) then
        print *, 'FATAL: reconstruct() called at order>=3 but compute_cell_moments ', &
          'was never called -- the order-3 Taylor polynomial would silently carry the ', &
          'wrong cell average (see header comment above compute_cell_moments). Call ', &
          'compute_cell_moments(mesh) once, right after compute_geometry_mesh.'
        error stop 1
      end if
      ! Build from the cell average, subtracting the geometric curvature
      ! moment so the polynomial average remains the finite-volume state.
      var_try = prim(:, i) + matmul(grad(:, :, i), dx)
      do j = 1, 3
        do k = 1, 3
          var_try = var_try + 0.5_DOUBLE * hess(:, j, k, i) &
            * (dx(j) * dx(k) - cell_moment(j, k, i))
        end do
      end do
      w_try = 0.0_DOUBLE
      if (var_try(1) > 1.0e-12_DOUBLE) w_try = conserv_to_primit(var_try)
      if (physical_state(w_try, conserv_to_primit(prim(:, i)))) w = w_try
    end if

    ! Enforce positivity (safety net)
    w(1) = max(w(1), 1.0e-12_DOUBLE)
    w(5) = max(w(5), 1.0e-12_DOUBLE)
  end function reconstruct

	! Returns .true. if w_cand is a physically acceptable reconstruction
  ! relative to the reference state w_ref.
  ! Rejects: negative rho or p; velocity more than 20x the reference speed + c.
  pure function physical_state(w_cand, w_ref) result(ok)
    real(kind=DOUBLE), dimension(5), intent(in) :: w_cand, w_ref
    logical :: ok
    real(kind=DOUBLE) :: spd_ref, spd_cand, c_ref

    ok = .false.
    if (w_cand(1) <= 0.0_DOUBLE) return
    if (w_cand(5) <= 0.0_DOUBLE) return

    ! Velocity magnitude check
    spd_ref  = w_ref(2)**2  + w_ref(3)**2  + w_ref(4)**2
    spd_cand = w_cand(2)**2 + w_cand(3)**2 + w_cand(4)**2
    c_ref    = gamma * w_ref(5) / max(w_ref(1), 1.0e-16_DOUBLE)
    if (spd_cand > 400.0_DOUBLE * (spd_ref + c_ref)) return   ! 20x speed limit

    ok = .true.
  end function physical_state

	! ================================================================
  ! Internal subroutines
  ! ================================================================

  ! Second geometric moment of each cell about its own centroid, so that
  ! reconstruct()'s order-3 Taylor polynomial has the correct cell AVERAGE,
  ! not just the correct centroid value (same as euler_ho's version).
  subroutine compute_cell_moments(mesh)
    type(mesh_type), intent(in) :: mesh

    integer(kind=ENTIER) :: i, k, n_v, jj, kk
    real(kind=DOUBLE), dimension(:, :), allocatable :: vcoords, pts
    real(kind=DOUBLE), dimension(:), allocatable :: wts
    real(kind=DOUBLE), dimension(3) :: xc

    if (allocated(cell_moment)) deallocate(cell_moment)
    allocate(cell_moment(3, 3, mesh%n_elems))
    cell_moment = 0.0_DOUBLE

    do i = 1, mesh%n_elems
      n_v = mesh%elem(i)%n_vert
      if (n_v /= 4 .and. n_v /= 5 .and. n_v /= 6 .and. n_v /= 8) cycle
      allocate(vcoords(3, n_v))
      do k = 1, n_v
        vcoords(:, k) = mesh%vert(mesh%elem(i)%vert(k))%coord
      end do
      call volume_quad_pts(n_v, vcoords, 2_ENTIER, pts, wts)
      deallocate(vcoords)

      xc = mesh%elem(i)%coord
      do jj = 1, 3
        do kk = 1, 3
          cell_moment(jj, kk, i) = sum(wts * (pts(jj, :) - xc(jj)) * (pts(kk, :) - xc(kk))) &
            / max(mesh%elem(i)%volume, 1.0e-300_DOUBLE)
        end do
      end do
      deallocate(pts, wts)
    end do
  end subroutine compute_cell_moments

  ! Cell gradients (and Hessians at order 3) of the reconstructed variables (conservative at order 3, primitive at
  ! order 2) by deriv_method ('aho', 'gg2' or 'cweno'), then limited
  subroutine reconstruction(mesh, qpw, prim, grad, hess, grad_p, hess_p, num_procs, mpi_send_recv)
    type(mesh_type), intent(in) :: mesh
    real(kind=DOUBLE), dimension(:, :, :), intent(in) :: qpw
    real(kind=DOUBLE), dimension(5, mesh%n_elems), intent(in) :: prim
    real(kind=DOUBLE), dimension(5, 3, mesh%n_elems), intent(inout) :: grad
    real(kind=DOUBLE), dimension(:, :, :, :), allocatable, intent(inout) :: hess
    real(kind=DOUBLE), dimension(5, 3, mesh%n_vert), intent(inout) :: grad_p
    real(kind=DOUBLE), dimension(:, :, :, :), allocatable, intent(inout) :: hess_p
    integer, intent(in) :: num_procs
    type(mpi_send_recv_type), intent(inout) :: mpi_send_recv

    real(kind=DOUBLE), dimension(:, :), allocatable :: grad_flat, hess_flat
    real(kind=DOUBLE), dimension(:, :), allocatable :: grad_p_flat, hess_p_flat
    integer(kind=ENTIER) :: e, v, dir1, dir2, iface, iq, n_qp, id
    logical :: invalid_state
    real(kind=DOUBLE), dimension(:), allocatable :: oi1
    logical, dimension(:), allocatable :: ok1
    real(kind=DOUBLE), dimension(:, :), allocatable :: grad0_flat
    integer(kind=ENTIER) :: it

    aho_use_green_gauss = .true.

    if (oi_per_variable) then
      if (.not. allocated(oi_ref2)) allocate(oi_ref2(5, mesh%n_elems))
      do e = 1, mesh%n_elems
        block
          real(kind=DOUBLE) :: wr(5), v2
          wr = prim(:, e)
          if (order >= 3) wr = conserv_to_primit(prim(:, e))
          v2 = sum(wr(2:4)**2) + gamma*wr(5)/wr(1)   ! |u|^2 + c^2: no blow-up where u = 0
          oi_ref2(1, e) = wr(1)**2
          if (order >= 3) then
            oi_ref2(2:4, e) = wr(1)**2*v2; oi_ref2(5, e) = prim(5, e)**2
          else
            oi_ref2(2:4, e) = v2; oi_ref2(5, e) = wr(5)**2
          end if
        end block
      end do
    end if

    if (deriv_method == 'cweno') then
      if (order < 3 .or. .not. allocated(hess)) error stop "deriv_method='cweno' is the order 3 reconstruction"
      if (.not. cw_ready) call setup_cweno(mesh, boundary_2d, cell_moment, num_procs, mpi_send_recv)
      cw_ready = .true.
      call cweno_derivatives(mesh, prim, grad, hess, num_procs, mpi_send_recv)
      if (allocated(hess_p)) call cell_polys_at_vertices(mesh, grad, hess, grad_p, hess_p)
    else if (deriv_method == 'gg2') then
      call gg2_derivatives()
    else
    ! Flat layout of the aho module: component (dir-1)*nc_in + v
    allocate(grad_flat(15, mesh%n_elems))
    allocate(grad_p_flat(15, mesh%n_vert))
    call compute_next_order_derivative(mesh, 3_ENTIER, 5_ENTIER, boundary_2d, &
      prim, grad_flat, deriv_order=1_ENTIER, dphi_v_out=grad_p_flat, oi_v_out=oi1, valid_v_out=ok1)
    if (num_procs > 1) call mpi_memory_exchange(mpi_send_recv, mesh%n_elems, 15_ENTIER, grad_flat)
    if (num_procs > 1) call mpi_memory_exchange_vert_data(mesh, mpi_send_recv, 15_ENTIER, grad_p_flat)

    do e = 1, mesh%n_vert
      do dir1 = 1, 3
        do v = 1, 5
          grad_p(v, dir1, e) = grad_p_flat((dir1-1)*5 + v, e)
        end do
      end do
    end do

    if (order >= 3 .and. allocated(hess) .and. allocated(hess_p)) then
      allocate(hess_flat(45, mesh%n_elems))
      allocate(hess_p_flat(45, mesh%n_vert))
      call compute_next_order_derivative(mesh, 3_ENTIER, 15_ENTIER, boundary_2d, &
        grad_flat, hess_flat, deriv_order=2_ENTIER, dphi_v_out=hess_p_flat)
      if (num_procs > 1) call mpi_memory_exchange(mpi_send_recv, mesh%n_elems, 45_ENTIER, hess_flat)
      if (num_procs > 1) call mpi_memory_exchange_vert_data(mesh, mpi_send_recv, 45_ENTIER, hess_p_flat)
      if (grad_2exact > 0) then
        if (.not. allocated(q2_err)) call setup_grad_2exact(mesh)
        grad0_flat = grad_flat
        do it = 1, grad_2exact
          grad_flat = grad0_flat
          call correct_grad_2exact(mesh, oi1, ok1, hess_flat, grad_flat)
          if (num_procs > 1) call mpi_memory_exchange(mpi_send_recv, mesh%n_elems, 15_ENTIER, grad_flat)
          if (it == grad_2exact) exit
          deallocate(hess_p_flat)
          call compute_next_order_derivative(mesh, 3_ENTIER, 15_ENTIER, boundary_2d, &
            grad_flat, hess_flat, deriv_order=2_ENTIER, dphi_v_out=hess_p_flat)
          if (num_procs > 1) call mpi_memory_exchange(mpi_send_recv, mesh%n_elems, 45_ENTIER, hess_flat)
          if (num_procs > 1) call mpi_memory_exchange_vert_data(mesh, mpi_send_recv, 45_ENTIER, hess_p_flat)
        end do
      end if

      do e = 1, mesh%n_elems
        do dir2 = 1, 3
          do dir1 = 1, 3
            do v = 1, 5
              hess(v, dir1, dir2, e) = hess_flat((dir2-1)*15 + (dir1-1)*5 + v, e)
            end do
          end do
        end do
      end do
      deallocate(hess_flat)
      do e = 1, mesh%n_vert
        do dir2 = 1, 3
          do dir1 = 1, 3
            do v = 1, 5
              hess_p(v, dir1, dir2, e) = hess_p_flat((dir2-1)*15 + (dir1-1)*5 + v, e)
            end do
          end do
        end do
      end do
      if (mp_node_2exact) then
        if (.not. allocated(q2_err)) call setup_grad_2exact(mesh)
        call correct_node_grad_2exact(mesh, hess_p, grad_p_flat)
        if (num_procs > 1) call mpi_memory_exchange_vert_data(mesh, mpi_send_recv, 15_ENTIER, grad_p_flat)
        do e = 1, mesh%n_vert
          do dir1 = 1, 3
            do v = 1, 5
              grad_p(v, dir1, e) = grad_p_flat((dir1-1)*5 + v, e)
            end do
          end do
        end do
      end if
      deallocate(hess_p_flat)
    end if

    do e = 1, mesh%n_elems
      do dir1 = 1, 3
        do v = 1, 5
          grad(v, dir1, e) = grad_flat((dir1-1)*5 + v, e)
        end do
      end do
    end do
    deallocate(grad_flat)
    end if

    if (subface_quadrature_id == SUBFACE_QUAD_SIMPSON) then
      n_qp = 9
    else
      n_qp = 4
    end if
    if (smooth_positivity) then
      call scale_to_positive(mesh, qpw, prim, grad, hess, num_procs, mpi_send_recv)
      return
    end if
    n_theta = 0; theta_min = 1.0_DOUBLE
    do e = 1, mesh%n_elems
      invalid_state = .false.
      if (subface_quad) then
        do iface = 1, mesh%elem(e)%n_sub_faces
          id = mesh%elem(e)%sub_face(iface)
          do iq = 1, n_qp
            if (.not. positive_reconstruction_at(prim, grad, hess, e, qpw(1:3, iq, id), &
                mesh%elem(e)%coord)) then
              invalid_state = .true.
              exit
            end if
          end do
          if (invalid_state) exit
        end do
      else
        do iface = 1, mesh%elem(e)%n_faces
          id = mesh%elem(e)%face(iface)
          if (mesh%face(id)%n_vert /= 4 .and. mesh%face(id)%n_vert /= 3) cycle
          if (boundary_2d .and. abs(abs(mesh%face(id)%norm(3)) - 1.0_DOUBLE) < 1.0e-6_DOUBLE) cycle
          do iq = 1, merge(3, n_qp, mesh%face(id)%n_vert == 3)
            if (.not. positive_reconstruction_at(prim, grad, hess, e, qpw(1:3, iq, id), &
                mesh%elem(e)%coord)) then
              invalid_state = .true.
              exit
            end if
          end do
          if (invalid_state) exit
        end do
      end if
      if (invalid_state) then
        if (.not. mesh%elem(e)%is_ghost) n_theta = n_theta + 1
        grad(:, :, e) = 0.0_DOUBLE
        if (allocated(hess)) hess(:, :, :, e) = 0.0_DOUBLE
      end if
    end do

  contains
    ! scale of each variable: rho^2, rho^2 (|u|^2 + c^2) or |u|^2 + c^2, (rho E)^2 or p^2
    subroutine gg2_derivatives()
      real(kind=DOUBLE), allocatable :: sc(:, :)
      real(kind=DOUBLE) :: wr(5), v2
      if (.not. deriv_ready) then
        if (allocated(deriv_bclose)) then
          call setup_derivatives(mesh, boundary_2d, num_procs, mpi_send_recv, deriv_bclose)
        else
          call setup_derivatives(mesh, boundary_2d, num_procs, mpi_send_recv)
        end if
      end if
      deriv_ready = .true.
      if (.not. allocated(deriv_ub)) then
        allocate(deriv_ub(5, mesh%n_sub_faces)); deriv_ub = 0.0_DOUBLE
      end if
      allocate(sc(5, mesh%n_elems))
      do e = 1, mesh%n_elems
        wr = prim(:, e)
        if (order >= 3) wr = conserv_to_primit(prim(:, e))
        v2 = sum(wr(2:4)**2) + gamma*wr(5)/wr(1)
        sc(1, e) = wr(1)**2
        if (order >= 3) then
          sc(2:4, e) = wr(1)**2*v2; sc(5, e) = prim(5, e)**2
        else
          sc(2:4, e) = v2; sc(5, e) = wr(5)**2
        end if
      end do
      if (order >= 3 .and. allocated(hess) .and. allocated(hess_p) .and. hess_cut /= 2) then
        call compute_derivatives(mesh, num_procs, mpi_send_recv, 5_ENTIER, prim, sc, deriv_ub, grad, grad_p, hess, hess_p)
        if (hess_cut == 1) then
          do e = 1, mesh%n_elems
            if (touches_wall(e)) hess(:, :, :, e) = 0.0_DOUBLE
          end do
        end if
        if (hess_cut == 3) hess = 0.0_DOUBLE
        if (hess_cut == 4) call compute_derivatives(mesh, num_procs, mpi_send_recv, 5_ENTIER, prim, sc, deriv_ub, grad, grad_p)
        if (hess_cut == 5) then
          do e = 1, mesh%n_elems
            if (aspect(e) > 5.0_DOUBLE) hess(:, :, :, e) = 0.0_DOUBLE
          end do
        end if
        if (hess_cut == 6) then
          do e = 1, mesh%n_elems
            if (aspect(e) <= 5.0_DOUBLE) hess(:, :, :, e) = 0.0_DOUBLE
          end do
        end if
        if (mr_weno) call mr_blend(sc)
      else
        if (allocated(hess)) hess = 0.0_DOUBLE
        if (allocated(hess_p)) hess_p = 0.0_DOUBLE
        call compute_derivatives(mesh, num_procs, mpi_send_recv, 5_ENTIER, prim, sc, deriv_ub, grad, grad_p)
      end if
      if (wall_cells_o1) then
        do e = 1, mesh%n_elems
          if (.not. touches_wall(e)) cycle
          grad(:, :, e) = 0.0_DOUBLE
          if (allocated(hess)) hess(:, :, :, e) = 0.0_DOUBLE
        end do
      end if
      if (der_relax > 0.0_DOUBLE .and. relax_slot > 0) call relax()
    end subroutine gg2_derivatives

    subroutine relax()
      logical :: h3
      h3 = order >= 3 .and. allocated(hess)
      if (.not. allocated(rel_g)) then
        allocate(rel_g(5, 3, mesh%n_elems, 2))
        if (h3) allocate(rel_h(5, 3, 3, mesh%n_elems, 2))
      end if
      if (rel_set(relax_slot)) then
        grad = (1.0_DOUBLE - der_relax)*grad + der_relax*rel_g(:, :, :, relax_slot)
        if (h3) hess = (1.0_DOUBLE - der_relax)*hess + der_relax*rel_h(:, :, :, :, relax_slot)
      end if
      rel_g(:, :, :, relax_slot) = grad
      if (h3) rel_h(:, :, :, :, relax_slot) = hess
      rel_set(relax_slot) = .true.
    end subroutine relax

    ! p = g2-linear + s (p3 - g2-linear), s = w_h/gamma_h ; beta = variance over the cell (cell_moment M)
    subroutine mr_blend(sc)
      real(kind=DOUBLE), intent(in) :: sc(:, :)
      real(kind=DOUBLE), allocatable :: g2(:, :, :), g2v(:, :, :)
      real(kind=DOUBLE) :: m(3, 3), hm(3, 3), b2, b3, tau, ah, al, s
      integer(kind=ENTIER) :: n
      allocate(g2(5, 3, mesh%n_elems), g2v(5, 3, mesh%n_vert))
      call compute_derivatives(mesh, num_procs, mpi_send_recv, 5_ENTIER, prim, sc, deriv_ub, g2, g2v)
      if (.not. allocated(mr_sig)) allocate(mr_sig(mesh%n_elems))
      n = merge(2, 3, boundary_2d)
      do e = 1, mesh%n_elems
        m = 0.0_DOUBLE; m(1:n, 1:n) = cell_moment(1:n, 1:n, e)
        mr_sig(e) = huge(1.0_DOUBLE)
        do v = 1, 5
          b2 = dot_product(g2(v, :, e), matmul(m, g2(v, :, e)))/sc(v, e)
          hm = matmul(hess(v, :, :, e), m)
          b3 = (dot_product(grad(v, :, e), matmul(m, grad(v, :, e))) + 0.5_DOUBLE*sum(hm*transpose(hm)))/sc(v, e)
          tau = abs(b3 - b2)
          ah = mr_gamma*(1.0_DOUBLE + tau/(b3 + mr_eps))**weno_power
          al = (1.0_DOUBLE - mr_gamma)*(1.0_DOUBLE + tau/(b2 + mr_eps))**weno_power
          s = ah/(ah + al)/mr_gamma
          grad(v, :, e) = g2(v, :, e) + s*(grad(v, :, e) - g2(v, :, e))
          hess(v, :, :, e) = s*hess(v, :, :, e)
          mr_sig(e) = min(mr_sig(e), s)
        end do
      end do
    end subroutine mr_blend

    ! diagnostic: sqrt(max/min eigenvalue) of the cell second moments (in-plane block in 2d)
    real(kind=DOUBLE) function aspect(c)
      integer(kind=ENTIER), intent(in) :: c
      real(kind=DOUBLE) :: m(3, 3), lam(3), wk(20)
      integer :: n, info
      n = merge(2, 3, boundary_2d)
      m = cell_moment(:, :, c)
      call dsyev('N', 'U', n, m, 3, lam, wk, 20, info)
      aspect = sqrt(lam(n)/max(lam(1), tiny(1.0_DOUBLE)))
    end function aspect

    logical function touches_wall(c)
      integer(kind=ENTIER), intent(in) :: c
      integer(kind=ENTIER) :: k, j, sf
      touches_wall = .false.
      do k = 1, mesh%elem(c)%n_vert
        do j = 1, mesh%vert(mesh%elem(c)%vert(k))%n_sub_faces_neigh
          sf = mesh%vert(mesh%elem(c)%vert(k))%sub_face_neigh(j)
          if (mesh%face(mesh%sub_face(sf)%mesh_face)%right_neigh > 0 .or. deriv_bclose(sf)) cycle
          if (boundary_2d .and. abs(mesh%sub_face(sf)%norm(3)) > 0.5_DOUBLE) cycle
          touches_wall = .true.
          return
        end do
      end do
    end function touches_wall
  end subroutine reconstruction

  ! theta in [0,1] per cell: u_c + theta (u(x) - u_c), rho first then p (concave: the chord bound suffices)
  subroutine scale_to_positive(mesh, qpw, prim, grad, hess, num_procs, mpi_send_recv)
    type(mesh_type), intent(in) :: mesh
    real(kind=DOUBLE), dimension(:, :, :), intent(in) :: qpw
    real(kind=DOUBLE), dimension(5, mesh%n_elems), intent(in) :: prim
    real(kind=DOUBLE), dimension(5, 3, mesh%n_elems), intent(inout) :: grad
    real(kind=DOUBLE), dimension(:, :, :, :), allocatable, intent(inout) :: hess
    integer, intent(in) :: num_procs
    type(mpi_send_recv_type), intent(inout) :: mpi_send_recv
    real(kind=DOUBLE), allocatable :: th(:, :), blo(:, :), bhi(:, :), rng(:, :)
    real(kind=DOUBLE) :: wn(5), es
    integer(kind=ENTIER) :: e, k, iq, id, n_qp, j, c
    n_qp = merge(9, 4, subface_quadrature_id == SUBFACE_QUAD_SIMPSON)
    allocate(th(1, mesh%n_elems)); th = 1.0_DOUBLE
    if (bound_relax >= 0.0_DOUBLE) then
      allocate(blo(2, mesh%n_elems), bhi(2, mesh%n_elems), rng(2, mesh%n_elems))
      blo = huge(1.0_DOUBLE); bhi = -huge(1.0_DOUBLE)
      do e = 1, mesh%n_elems
        if (mesh%elem(e)%is_ghost) cycle
        do k = 1, mesh%elem(e)%n_vert
          do j = 1, mesh%vert(mesh%elem(e)%vert(k))%n_elems_neigh
            c = mesh%vert(mesh%elem(e)%vert(k))%elem_neigh(j)
            wn = prim(:, c)
            if (order >= 3) wn = conserv_to_primit(prim(:, c))
            blo(:, e) = min(blo(:, e), wn((/1, 5/))); bhi(:, e) = max(bhi(:, e), wn((/1, 5/)))
          end do
        end do
        wn = bhi(:, e) - blo(:, e); rng(:, e) = wn(1:2)
        blo(:, e) = blo(:, e) - bound_relax*wn(1:2); bhi(:, e) = bhi(:, e) + bound_relax*wn(1:2)
      end do
    end if
    do e = 1, mesh%n_elems
      if (mesh%elem(e)%is_ghost) cycle
      es = 0.0_DOUBLE
      do k = 1, merge(mesh%elem(e)%n_sub_faces, mesh%elem(e)%n_faces, subface_quad)
        if (subface_quad) then
          id = mesh%elem(e)%sub_face(k)
          do iq = 1, n_qp
            th(1, e) = min(th(1, e), theta_at(qpw(1:3, iq, id)))
          end do
        else
          id = mesh%elem(e)%face(k)
          if (mesh%face(id)%n_vert /= 4 .and. mesh%face(id)%n_vert /= 3) cycle
          if (boundary_2d .and. abs(abs(mesh%face(id)%norm(3)) - 1.0_DOUBLE) < 1.0e-6_DOUBLE) cycle
          do iq = 1, merge(3_ENTIER, n_qp, mesh%face(id)%n_vert == 3)
            th(1, e) = min(th(1, e), theta_at(qpw(1:3, iq, id)))
          end do
        end if
      end do
      do k = 1, mesh%elem(e)%n_vert
        th(1, e) = min(th(1, e), theta_at(mesh%vert(mesh%elem(e)%vert(k))%coord))
      end do
      if (bound_smooth > 0) th(1, e) = min(th(1, e), 1.0_DOUBLE/(1.0_DOUBLE + es))
    end do
    n_theta = count(th(1, :) < 1.0_DOUBLE); theta_min = minval(th)
    if (.not. allocated(diag_theta)) allocate(diag_theta(mesh%n_elems))
    diag_theta = th(1, :)
    if (num_procs > 1) call mpi_memory_exchange(mpi_send_recv, mesh%n_elems, 1_ENTIER, th)
    do e = 1, mesh%n_elems
      grad(:, :, e) = th(1, e)*grad(:, :, e)
      if (order >= 3 .and. allocated(hess)) then
        hess(:, :, :, e) = th(1, e)*hess(:, :, :, e)
      end if
    end do
  contains
    real(kind=DOUBLE) function theta_at(x) result(t)
      real(kind=DOUBLE), intent(in) :: x(3)
      real(kind=DOUBLE) :: dx(3), du(5), w(5), wc(5), rmin, pmin
      integer(kind=ENTIER) :: a, b
      dx = x - mesh%elem(e)%coord
      du = matmul(grad(:, :, e), dx)
      if (order >= 3 .and. allocated(hess)) then
        do b = 1, 3
          do a = 1, 3
            du = du + 0.5_DOUBLE*hess(:, a, b, e)*(dx(a)*dx(b) - cell_moment(a, b, e))
          end do
        end do
        wc = conserv_to_primit(prim(:, e))
      else
        wc = prim(:, e)
      end if
      rmin = theta_floor*wc(1); pmin = theta_floor*wc(5)
      t = 1.0_DOUBLE
      if (wc(1) + du(1) < rmin) t = (wc(1) - rmin)/(-du(1))
      if (order >= 3) then
        w = conserv_to_primit(prim(:, e) + t*du)
      else
        w = wc + t*du
      end if
      if (w(5) < pmin) t = t*(wc(5) - pmin)/(wc(5) - w(5))
      if (bound_relax < 0.0_DOUBLE) return
      if (allocated(bound_exempt)) then
        if (bound_exempt(e)) return
      end if
      if (bound_smooth > 0) then
        if (order >= 3) then
          w = conserv_to_primit(prim(:, e) + t*du)
        else
          w = wc + t*du
        end if
        es = es + excess(t*du(1), 1, wc(1)) + excess(w(5) - wc(5), 5, wc(5))
        if (bound_smooth == 2) return
      end if
      if (du(1) > 0.0_DOUBLE) t = min(t, max(0.0_DOUBLE, (bhi(1, e) - wc(1))/du(1)))
      if (du(1) < 0.0_DOUBLE) t = min(t, max(0.0_DOUBLE, (blo(1, e) - wc(1))/du(1)))
      do a = 1, 3   ! secant on p (nonlinear in t at order 3)
        if (order >= 3) then
          w = conserv_to_primit(prim(:, e) + t*du)
        else
          w = wc + t*du
        end if
        if (w(5) > bhi(2, e) .and. w(5) > wc(5)) t = t*max(0.0_DOUBLE, bhi(2, e) - wc(5))/(w(5) - wc(5))
        if (w(5) < blo(2, e) .and. w(5) < wc(5)) t = t*max(0.0_DOUBLE, wc(5) - blo(2, e))/(wc(5) - w(5))
      end do
    end function theta_at

    ! 1/theta - 1 for an excursion dq of variable iv (1: rho, 5: p): q_c + theta dq = q_c + f(dq),
    ! f = dq up to A, else A + R tanh((dq - A)/R), A distance to m, M (1) or to the relaxed bound (2), R = r (M - m)
    real(kind=DOUBLE) function excess(dq, iv, wcv) result(x)
      real(kind=DOUBLE), intent(in) :: dq, wcv
      integer, intent(in) :: iv
      real(kind=DOUBLE) :: a, r, f
      integer :: j
      j = merge(1, 2, iv == 1)
      r = bound_relax*rng(j, e)
      if (dq > 0.0_DOUBLE) then
        a = max(0.0_DOUBLE, bhi(j, e) - merge(r, 0.0_DOUBLE, bound_smooth == 1) - wcv)
      else
        a = max(0.0_DOUBLE, wcv - (blo(j, e) + merge(r, 0.0_DOUBLE, bound_smooth == 1)))
      end if
      x = 0.0_DOUBLE
      if (abs(dq) <= a) return
      f = a
      if (r > 0.0_DOUBLE) f = a + r*tanh((abs(dq) - a)/r)
      x = 1.0e30_DOUBLE
      if (f > 0.0_DOUBLE) x = abs(dq)/f - 1.0_DOUBLE
    end function excess
  end subroutine scale_to_positive

  ! Nodal-gradient error of q_bb = x_b^2/2 and q_bc = x_b x_c (b<c), from their exact cell averages
  subroutine setup_grad_2exact(mesh)
    type(mesh_type), intent(in) :: mesh
    integer(kind=ENTIER), parameter :: ib(6) = (/1, 2, 3, 1, 1, 2/), ic(6) = (/1, 2, 3, 2, 3, 3/)
    real(kind=DOUBLE), dimension(:, :), allocatable :: qf, dq, dqv
    logical, dimension(:), allocatable :: okv
    real(kind=DOUBLE), dimension(3) :: x, gex
    integer(kind=ENTIER) :: e, i, iv, a, b, nd

    allocate(qf(9, mesh%n_elems), dq(27, mesh%n_elems))
    do e = 1, mesh%n_elems
      x = mesh%elem(e)%coord
      do i = 1, 6
        if (i <= 3) then
          qf(i, e) = 0.5_DOUBLE * (x(ib(i))**2 + cell_moment(ib(i), ib(i), e))
        else
          qf(i, e) = x(ib(i)) * x(ic(i)) + cell_moment(ib(i), ic(i), e)
        end if
      end do
      qf(7:9, e) = x
    end do
    ! x, y, z appended: a vertex is used only if its stencil recovers their gradients exactly
    call compute_next_order_derivative(mesh, 3_ENTIER, 9_ENTIER, boundary_2d, &
      qf, dq, deriv_order=2_ENTIER, dphi_v_out=dqv, valid_v_out=okv)
    allocate(q2_err(3, 6, mesh%n_vert), q2_ok(mesh%n_vert))
    q2_err = 0.0_DOUBLE
    do iv = 1, mesh%n_vert
      q2_ok(iv) = okv(iv) .and. (aho_gg_boundary_ls .or. .not. mesh%vert(iv)%is_bound)
      nd = merge(2, 3, boundary_2d)
      do a = 1, nd
        do b = 1, nd
          if (abs(dqv((a-1)*9 + 6 + b, iv) - merge(1.0_DOUBLE, 0.0_DOUBLE, a == b)) > 1.0e-8_DOUBLE) q2_ok(iv) = .false.
        end do
      end do
      if (.not. q2_ok(iv)) cycle
      x = mesh%vert(iv)%coord
      do i = 1, 6
        gex = 0.0_DOUBLE
        if (i <= 3) then
          gex(ib(i)) = x(ib(i))
        else
          gex(ib(i)) = x(ic(i)); gex(ic(i)) = x(ib(i))
        end if
        q2_err(:, i, iv) = dqv((/i, 9 + i, 18 + i/), iv) - gex
        if (boundary_2d .and. (ib(i) == 3 .or. ic(i) == 3)) q2_err(:, i, iv) = 0.0_DOUBLE
      end do
      if (boundary_2d) q2_err(3, :, iv) = 0.0_DOUBLE
    end do
    deallocate(qf, dq, dqv, okv)
  end subroutine setup_grad_2exact

  ! grad_c += sum_v w_v [ H_c (x_c - x_v) - E_v(H_c) ], same vertex weights as the gradient blend
  subroutine correct_grad_2exact(mesh, oi1, ok1, hess_flat, grad_flat)
    type(mesh_type), intent(in) :: mesh
    real(kind=DOUBLE), dimension(:), intent(in) :: oi1
    logical, dimension(:), intent(in) :: ok1
    real(kind=DOUBLE), dimension(:, :), intent(in) :: hess_flat
    real(kind=DOUBLE), dimension(:, :), intent(inout) :: grad_flat
    integer(kind=ENTIER), parameter :: ib(6) = (/1, 2, 3, 1, 1, 2/), ic(6) = (/1, 2, 3, 2, 3, 3/)
    real(kind=DOUBLE), dimension(:, :), allocatable :: num
    real(kind=DOUBLE), dimension(:), allocatable :: den
    real(kind=DOUBLE), dimension(5, 3, 3) :: h
    real(kind=DOUBLE), dimension(5, 6) :: hq
    real(kind=DOUBLE), dimension(3) :: dx
    real(kind=DOUBLE) :: w, sv
    integer(kind=ENTIER) :: iv, j, e, a, b, c, v, i

    allocate(num(15, mesh%n_elems), den(mesh%n_elems))
    num = 0.0_DOUBLE; den = 0.0_DOUBLE
    do iv = 1, mesh%n_vert
      if (.not. (ok1(iv) .and. q2_ok(iv))) cycle
      w = vertex_weno_weight(iv, oi1(iv))
      do j = 1, mesh%vert(iv)%n_sub_elems_neigh
        e = mesh%sub_elem(mesh%vert(iv)%sub_elem_neigh(j))%mesh_elem
        sv = mesh%sub_elem(mesh%vert(iv)%sub_elem_neigh(j))%volume * w
        do c = 1, 3
          do b = 1, 3
            h(:, b, c) = 0.5_DOUBLE * (hess_flat((c-1)*15 + (b-1)*5 + 1:(c-1)*15 + (b-1)*5 + 5, e) &
              + hess_flat((b-1)*15 + (c-1)*5 + 1:(b-1)*15 + (c-1)*5 + 5, e))
          end do
        end do
        do i = 1, 6
          hq(:, i) = h(:, ib(i), ic(i))
        end do
        dx = mesh%elem(e)%coord - mesh%vert(iv)%coord
        if (boundary_2d) dx(3) = 0.0_DOUBLE
        do a = 1, 3
          do v = 1, 5
            num((a-1)*5 + v, e) = num((a-1)*5 + v, e) + sv * (sum(h(v, a, :) * dx) &
              - sum(q2_err(a, :, iv) * hq(v, :)))
          end do
        end do
        den(e) = den(e) + sv
      end do
    end do
    do e = 1, mesh%n_elems
      if (den(e) > 0.0_DOUBLE) grad_flat(:, e) = grad_flat(:, e) + num(:, e) / den(e)
    end do
    deallocate(num, den)
  end subroutine correct_grad_2exact

  ! Nodal gradient minus its quadratic error E_v(H_v), H_v = symmetrised nodal Hessian
  subroutine correct_node_grad_2exact(mesh, hess_p, grad_p_flat)
    type(mesh_type), intent(in) :: mesh
    real(kind=DOUBLE), dimension(:, :, :, :), intent(in) :: hess_p
    real(kind=DOUBLE), dimension(:, :), intent(inout) :: grad_p_flat
    integer(kind=ENTIER), parameter :: ib(6) = (/1, 2, 3, 1, 1, 2/), ic(6) = (/1, 2, 3, 2, 3, 3/)
    integer(kind=ENTIER) :: iv, a, v, i
    real(kind=DOUBLE) :: hq(5, 6)
    do iv = 1, mesh%n_vert
      if (.not. q2_ok(iv)) cycle
      do i = 1, 6
        hq(:, i) = 0.5_DOUBLE * (hess_p(:, ib(i), ic(i), iv) + hess_p(:, ic(i), ib(i), iv))
      end do
      do a = 1, 3
        do v = 1, 5
          grad_p_flat((a-1)*5 + v, iv) = grad_p_flat((a-1)*5 + v, iv) - sum(q2_err(a, :, iv) * hq(v, :))
        end do
      end do
    end do
  end subroutine correct_node_grad_2exact

  logical function positive_reconstruction_at(prim, grad, hess, e, xq, xc) result(is_positive)
    real(kind=DOUBLE), dimension(:, :), intent(in) :: prim
    real(kind=DOUBLE), dimension(:, :, :), intent(in) :: grad
    real(kind=DOUBLE), dimension(:, :, :, :), allocatable, intent(in) :: hess
    integer(kind=ENTIER), intent(in) :: e
    real(kind=DOUBLE), dimension(3), intent(in) :: xq, xc

    real(kind=DOUBLE), dimension(3) :: dx
    real(kind=DOUBLE), dimension(5) :: state
    integer(kind=ENTIER) :: dir1, dir2

    dx = xq - xc
    if (order >= 3) then
      state = prim(:, e) + matmul(grad(:, :, e), dx)
      if (allocated(hess)) then
        do dir1 = 1, 3
          do dir2 = 1, 3
            state = state + 0.5_DOUBLE * hess(:, dir1, dir2, e) &
              * (dx(dir1) * dx(dir2) - cell_moment(dir1, dir2, e))
          end do
        end do
      end if
      if (state(1) <= 0.0_DOUBLE) then
        is_positive = .false.
        return
      end if
      state = conserv_to_primit(state)
    else
      state = prim(:, e) + matmul(grad(:, :, e), dx)
    end if
    is_positive = state(1) > 0.0_DOUBLE .and. state(5) > 0.0_DOUBLE
  end function positive_reconstruction_at

  pure function compute_subface_vert(mesh, i) result (coord)
    implicit none

    type(mesh_type), intent(in) :: mesh
    integer(kind=ENTIER), intent(in) :: i
    real(kind=DOUBLE), dimension(3,4) :: coord
    
    integer(kind=ENTIER) :: j, k, kp, km, idvp, idv, idvm
    integer(kind=ENTIER) :: id_sub_face, id_vert, id_face, id_elem
    real(kind=DOUBLE), dimension(3) :: cp, cpm, cpp

    id_vert = mesh%sub_face(i)%mesh_vert
    id_face = mesh%sub_face(i)%mesh_face
    
    coord=0.0_DOUBLE
    do k=1, mesh%face(id_face)%n_vert
      idv = mesh%face(id_face)%vert(k)
      if( idv == id_vert ) then
        kp = 1+mod((k-1)+1, mesh%face(id_face)%n_vert)
        km = 1+mod((k-1)-1+mesh%face(id_face)%n_vert,&
          mesh%face(id_face)%n_vert)
        exit
      end if
    end do
    idvp = mesh%face(id_face)%vert(kp)
    idvm = mesh%face(id_face)%vert(km)
    cp = mesh%vert(idv)%coord
    coord(:,1) = mesh%vert(id_vert)%coord
    coord(:,2) = 0.5_DOUBLE*(mesh%vert(idvm)%coord+cp) !cpm
    coord(:,3) = mesh%face(id_face)%coord
    coord(:,4) = 0.5_DOUBLE*(mesh%vert(idvp)%coord+cp) !cpp
  end function compute_subface_vert

  subroutine compute_sub_face_qpw(mesh, qpw)
    use quadrature_module
    type(mesh_type), intent(in) :: mesh
    real(kind=DOUBLE), allocatable, dimension(:, :, :), intent(out) :: qpw
    integer(kind=ENTIER) :: i, j, n_qp
    real(kind=DOUBLE), dimension(3,4) :: coord
    real(kind=DOUBLE), dimension(3,N_QP_SUBFACE_SIMPSON) :: pts
    real(kind=DOUBLE), dimension(N_QP_SUBFACE_SIMPSON) :: wts
    real(kind=DOUBLE), dimension(4) :: center

    n_qp = n_subface_quad_points()
    allocate(qpw(4,n_qp,mesh%n_sub_faces))

    do i=1,mesh%n_sub_faces
      coord = compute_subface_vert(mesh, i)
      if (order < 2) then
        center = 0.0_DOUBLE
        center(1:3) = coord(:,1)
        center(4) = mesh%sub_face(i)%area
        qpw(1:3,1,i) = center(1:3)
        qpw(4,1,i) = center(4)
      else if (subface_quadrature_id == SUBFACE_QUAD_SIMPSON) then
        call quad_simpson(coord, pts, wts)
        do j=1,n_qp
          qpw(1:3,j,i)=pts(:,j)
          qpw(4,j,i)=wts(j)
        end do
      else
        call quad_face_rule(coord, 2_ENTIER, pts(:,1:4), wts(1:4))
        do j=1,n_qp
          qpw(1:3,j,i)=pts(:,j)
          qpw(4,j,i)=wts(j)
        end do
      end if
    end do
  end subroutine compute_sub_face_qpw

  integer(kind=ENTIER) function n_subface_quad_points() result(n_qp)
    if (order < 2) then
      n_qp = 1
    else if (subface_quadrature_id == SUBFACE_QUAD_SIMPSON) then
      n_qp = N_QP_SUBFACE_SIMPSON
    else
      n_qp = 4  ! 2x2 Gauss rule
    end if
  end function n_subface_quad_points

  subroutine compute_face_qpw(mesh, qpw)
    use quadrature_module
    type(mesh_type), intent(in) :: mesh
    real(kind=DOUBLE), dimension(4,9,mesh%n_faces), intent(inout) :: qpw
    integer(kind=ENTIER) :: i, j
    real(kind=DOUBLE), dimension(3,4) :: coord
    real(kind=DOUBLE), dimension(3,9) :: pts
    real(kind=DOUBLE), dimension(9) :: wts
    real(kind=DOUBLE), dimension(3,4) :: face_coords
    real(kind=DOUBLE), dimension(3) :: center

    do i=1,mesh%n_faces
      qpw(:,:,i) = 0.0_DOUBLE
      pts = 0.0_DOUBLE
      wts = 0.0_DOUBLE
      if (mesh%face(i)%n_vert == 3 .and. order >= 2) then
        ! 3-point Gauss rule (degree 2), point j next to vertex j
        do j = 1, 3
          face_coords(:,j) = mesh%vert(mesh%face(i)%vert(j))%coord
        end do
        do j = 1, 3
          qpw(1:3,j,i) = (3.0_DOUBLE*face_coords(:,j) + sum(face_coords(:,1:3), dim=2)) / 6.0_DOUBLE
          qpw(4,j,i) = mesh%face(i)%area / 3.0_DOUBLE
        end do
        cycle
      end if
      if (mesh%face(i)%n_vert /= 4 .and. mesh%face(i)%n_vert /= 3) cycle
      if (mesh%face(i)%n_vert == 4) then
        do j = 1, 4
          face_coords(:,j) = mesh%vert(mesh%face(i)%vert(j))%coord
        end do
      end if
      if (order>=2) then
        if (subface_quadrature_id == SUBFACE_QUAD_SIMPSON) then
          call quad_simpson(face_coords, pts, wts)
        else
          call quad_face_rule(face_coords, 2, pts(:,1:4), wts(1:4))
        end if
        do j=1, 9
          qpw(1:3,j,i)=pts(:,j)
          qpw(4,j,i)=wts(j)
        end do
      else
        center = mesh%face(i)%coord
        do j=1,9
          qpw(1:3,j,i)=center
          qpw(4,j,i)=0.0_DOUBLE
        end do
        qpw(4,1,i)=mesh%face(i)%area
      end if
    end do
  end subroutine compute_face_qpw

subroutine quad_simpson(v, xn, w)
  ! v(1:3,4): vertici in ordine ciclico (non necessariamente complanari)
  ! xn/w: the 3x3 tensor-product Simpson rule on a bilinear subface.
  ! Se i vertici sono complanari e il quadrilatero e' convesso,
  ! e' esatta per polinomi di grado <= 2 nelle coordinate 3D.
  implicit none
  double precision, intent(in)  :: v(3,4)
  double precision, intent(out) :: xn(3,N_QP_SUBFACE_SIMPSON), w(N_QP_SUBFACE_SIMPSON)
  double precision, parameter :: sx(N_QP_SUBFACE_SIMPSON) = &
    [-1d0, 1d0, 1d0,-1d0, 0d0, 1d0, 0d0,-1d0, 0d0]
  double precision, parameter :: sy(N_QP_SUBFACE_SIMPSON) = &
    [-1d0,-1d0, 1d0, 1d0,-1d0, 0d0, 1d0, 0d0, 0d0]
  double precision, parameter :: w1(3) = [1d0/3d0, 4d0/3d0, 1d0/3d0]
  double precision :: xi, eta, n(4), dnx(4), dny(4)
  double precision :: tx(3), te(3), cr(3)
  integer :: k, i, ix, iy

  do k = 1, N_QP_SUBFACE_SIMPSON
     xi = sx(k); eta = sy(k)
     n(1) = 0.25d0*(1d0-xi)*(1d0-eta)
     n(2) = 0.25d0*(1d0+xi)*(1d0-eta)
     n(3) = 0.25d0*(1d0+xi)*(1d0+eta)
     n(4) = 0.25d0*(1d0-xi)*(1d0+eta)
     dnx(1) = -0.25d0*(1d0-eta); dny(1) = -0.25d0*(1d0-xi)
     dnx(2) =  0.25d0*(1d0-eta); dny(2) = -0.25d0*(1d0+xi)
     dnx(3) =  0.25d0*(1d0+eta); dny(3) =  0.25d0*(1d0+xi)
     dnx(4) = -0.25d0*(1d0+eta); dny(4) =  0.25d0*(1d0-xi)
     xn(:,k) = 0d0; tx = 0d0; te = 0d0
     do i = 1, 4
        xn(:,k) = xn(:,k) + n(i)*v(:,i)
        tx = tx + dnx(i)*v(:,i)
        te = te + dny(i)*v(:,i)
     end do
     cr(1) = tx(2)*te(3) - tx(3)*te(2)
     cr(2) = tx(3)*te(1) - tx(1)*te(3)
     cr(3) = tx(1)*te(2) - tx(2)*te(1)
     ix = nint(xi) + 2
     iy = nint(eta) + 2
     w(k) = w1(ix)*w1(iy)*sqrt(cr(1)**2 + cr(2)**2 + cr(3)**2)
  end do
end subroutine quad_simpson

subroutine compute_vol_qpw(mesh, qpw)
  use quadrature_module
  type(mesh_type), intent(in) :: mesh
  real(kind=DOUBLE), dimension(:,:,:), intent(inout) :: qpw
  integer(kind=ENTIER) :: i, j, nv
  real(kind=DOUBLE), dimension(:,:), allocatable :: coord, pts
  real(kind=DOUBLE), dimension(:), allocatable :: wts

  do i=1,mesh%n_elems
    qpw(:,:,i) = 0.0_DOUBLE
    if (order>=3) then
      nv = mesh%elem(i)%n_vert
      if (nv /= 6 .and. nv /= 8) then
        error stop 'compute_vol_qpw: expected prism or hexahedron cells'
      end if
      allocate(coord(3,nv))
      do j=1,nv
        coord(:,j) = mesh%vert(mesh%elem(i)%vert(j))%coord
      end do
      ! The degree-2 prism rule has 6 points and the hexahedron rule 8.
      call volume_quad_pts(nv, coord, 2_ENTIER, pts, wts)
      if (size(wts) > size(qpw,2)) then
        error stop 'compute_vol_qpw: quadrature workspace is too small'
      end if
      do j=1,size(wts)
        qpw(1:3,j,i)=pts(:,j)
        qpw(4,j,i)=wts(j)
      end do
      deallocate(coord, pts, wts)
    else
      qpw(1:3,1,i) = mesh%elem(i)%coord
      qpw(4,1,i) = mesh%elem(i)%volume
    end if
  end do
end subroutine compute_vol_qpw

! ================================================================
! Prism (wedge) rule: tensor product triangle x line
!   GMSH node order: v1,v2,v3 bottom triangle, v4,v5,v6 top
!   x(L,t) = (1-t)/2*(L1*v1+L2*v2+L3*v3) + (1+t)/2*(L1*v4+L2*v5+L3*v6)
!   t in [-1,1], L barycentric
!   Physical weight = w_tri_norm/2 * w_line * |det J(L,t)|
! ================================================================
subroutine prism_rule(coords, order, pts, wts)
  real(kind=DOUBLE), dimension(3, 6), intent(in)  :: coords
  integer(kind=ENTIER),               intent(in)  :: order
  real(kind=DOUBLE), dimension(:, :), intent(out) :: pts
  real(kind=DOUBLE), dimension(:),    intent(out) :: wts

  ! Triangle Gauss reference data (barycentric, weights sum to 1)
  integer(kind=ENTIER), parameter :: max_tri = 12, max_line = 5
  integer(kind=ENTIER) :: n_tri, n_line, i, j, k
  real(kind=DOUBLE), dimension(3, max_tri) :: L_tri
  real(kind=DOUBLE), dimension(max_tri)    :: w_tri
  real(kind=DOUBLE), dimension(max_line)   :: t_line, w_line
  real(kind=DOUBLE) :: L1, L2, L3, t, wl
  real(kind=DOUBLE), dimension(3) :: xbot, xtop
  real(kind=DOUBLE), dimension(3) :: dxdL1, dxdL2, dxdt
  real(kind=DOUBLE) :: jac

  ! tri_ref_rule now supports up to order 6 (2026-09-20, 12-pt Dunavant)
  ! and gauss1d caps at its own 5-pt rule (order>=5): a triangular-base
  ! prism is exactly this triangle rule times gauss1d in the extrusion
  ! direction, so raising the triangle side's degree is all a prism
  ! needs -- matching n_volume_quad_pts(6,order)'s tri-pts x line-pts
  ! count, no separate volume-specific rule required.
  call tri_ref_rule(order, n_tri, L_tri, w_tri)
  call gauss1d(order, n_line, t_line, w_line)

  k = 0
  do i = 1, n_tri
    L1 = L_tri(1, i); L2 = L_tri(2, i); L3 = L_tri(3, i)
    do j = 1, n_line
      t  = t_line(j); wl = w_line(j)
      k  = k + 1
      xbot = L1*coords(:,1) + L2*coords(:,2) + L3*coords(:,3)
      xtop = L1*coords(:,4) + L2*coords(:,5) + L3*coords(:,6)
      pts(:, k) = 0.5_DOUBLE*((1-t)*xbot + (1+t)*xtop)
      ! Jacobian columns
      dxdL1 = 0.5_DOUBLE*((1-t)*(coords(:,1)-coords(:,3)) &
                          +(1+t)*(coords(:,4)-coords(:,6)))
      dxdL2 = 0.5_DOUBLE*((1-t)*(coords(:,2)-coords(:,3)) &
                          +(1+t)*(coords(:,5)-coords(:,6)))
      dxdt  = 0.5_DOUBLE*(-xbot + xtop)
      jac   = abs(det3(reshape([dxdL1, dxdL2, dxdt], [3,3])))
      ! Factor 1/2: area of reference triangle in (L1,L2) coords
      wts(k) = 0.5_DOUBLE * w_tri(i) * wl * jac
    end do
  end do
end subroutine prism_rule

! ================================================================
! Tetrahedron rule
!   vertices: coords(:,1..4)
!   x = L1*v1+L2*v2+L3*v3+L4*v4, L1=1-L2-L3-L4
!   Jacobian: J = [v2-v1 | v3-v1 | v4-v1], constant
!   vol = |det J| / 6
!   w_gauss = w_norm * vol
! ================================================================
subroutine tet_rule(coords, order, pts, wts)
  real(kind=DOUBLE), dimension(3, 4), intent(in)  :: coords
  integer(kind=ENTIER),               intent(in)  :: order
  real(kind=DOUBLE), dimension(:, :), intent(out) :: pts
  real(kind=DOUBLE), dimension(:),    intent(out) :: wts

  real(kind=DOUBLE), dimension(3) :: v1, v2, v3, v4
  real(kind=DOUBLE) :: vol, a, b

  v1 = coords(:, 1); v2 = coords(:, 2)
  v3 = coords(:, 3); v4 = coords(:, 4)
  vol = abs(det3(reshape([v2-v1, v3-v1, v4-v1], [3, 3]))) / 6.0_DOUBLE

  select case (order)

  case (1)   ! 1 pt, centroid
    pts(:, 1) = (v1+v2+v3+v4) / 4.0_DOUBLE
    wts(1) = vol

  case (2)   ! 4 pts, Dunavant–Keast
    ! a = (5+3√5)/20,  b = (5-√5)/20
    a = (5.0_DOUBLE + 3.0_DOUBLE*sqrt(5.0_DOUBLE)) / 20.0_DOUBLE
    b = (5.0_DOUBLE -            sqrt(5.0_DOUBLE)) / 20.0_DOUBLE
    pts(:, 1) = a*v1 + b*v2 + b*v3 + b*v4
    pts(:, 2) = b*v1 + a*v2 + b*v3 + b*v4
    pts(:, 3) = b*v1 + b*v2 + a*v3 + b*v4
    pts(:, 4) = b*v1 + b*v2 + b*v3 + a*v4
    wts = vol / 4.0_DOUBLE

  case (3)   ! 5 pts, Keast order 3  (Felippa Table 9.4)
    ! centroid with negative weight, then 4 face-biased pts
    pts(:, 1) = (v1+v2+v3+v4) / 4.0_DOUBLE
    wts(1) = -4.0_DOUBLE / 5.0_DOUBLE * vol
    ! L = (1/2, 1/6, 1/6, 1/6) and permutations
    pts(:, 2) = 0.5_DOUBLE*v1 + (v2+v3+v4)/6.0_DOUBLE
    pts(:, 3) = 0.5_DOUBLE*v2 + (v1+v3+v4)/6.0_DOUBLE
    pts(:, 4) = 0.5_DOUBLE*v3 + (v1+v2+v4)/6.0_DOUBLE
    pts(:, 5) = 0.5_DOUBLE*v4 + (v1+v2+v3)/6.0_DOUBLE
    wts(2:5) = 9.0_DOUBLE / 20.0_DOUBLE * vol

  case (4)   ! 11-point Keast rule, exact for degree 4.
    ! Centroid, four-point S31 orbit and six-point S22 orbit.
    block
      real(kind=DOUBLE), parameter :: a = 1.0_DOUBLE/14.0_DOUBLE
      real(kind=DOUBLE), parameter :: b = 0.25_DOUBLE - sqrt(70.0_DOUBLE)/56.0_DOUBLE
      real(kind=DOUBLE), parameter :: wc = -148.0_DOUBLE/1875.0_DOUBLE
      real(kind=DOUBLE), parameter :: wa = 343.0_DOUBLE/7500.0_DOUBLE
      real(kind=DOUBLE), parameter :: wb = 56.0_DOUBLE/375.0_DOUBLE
      real(kind=DOUBLE) :: ca, cb
      ca = 1.0_DOUBLE - 3.0_DOUBLE*a
      cb = 0.5_DOUBLE - b
      pts(:, 1) = 0.25_DOUBLE*(v1+v2+v3+v4)
      wts(1) = wc * vol
      pts(:, 2) = a*v1 + a*v2 + a*v3 + ca*v4
      pts(:, 3) = a*v1 + a*v2 + ca*v3 + a*v4
      pts(:, 4) = a*v1 + ca*v2 + a*v3 + a*v4
      pts(:, 5) = ca*v1 + a*v2 + a*v3 + a*v4
      wts(2:5) = wa * vol
      pts(:, 6)  = b*v1 + b*v2 + cb*v3 + cb*v4
      pts(:, 7)  = b*v1 + cb*v2 + b*v3 + cb*v4
      pts(:, 8)  = b*v1 + cb*v2 + cb*v3 + b*v4
      pts(:, 9)  = cb*v1 + b*v2 + b*v3 + cb*v4
      pts(:, 10) = cb*v1 + b*v2 + cb*v3 + b*v4
      pts(:, 11) = cb*v1 + cb*v2 + b*v3 + b*v4
      wts(6:11) = wb * vol
    end block

  case default   ! 15-point rule, exact for degree 5; reused for order >= 6.
    ! The rule combines the centroid, two S31 orbits and one S22 orbit.
    ! Its degree-5 accuracy is verified; no degree-6 tetrahedron rule is
    ! available here, so order >= 6 uses this same rule.
    block
      real(kind=DOUBLE), parameter :: a  = 0.09198569323008009_DOUBLE
      real(kind=DOUBLE), parameter :: b  = 0.3196170515859492_DOUBLE
      real(kind=DOUBLE), parameter :: c  = 0.4438225029698707_DOUBLE
      real(kind=DOUBLE), parameter :: w0 = 0.1169962321923602_DOUBLE
      real(kind=DOUBLE), parameter :: w1 = 0.07196628338760167_DOUBLE
      real(kind=DOUBLE), parameter :: w2 = 0.06970310366278548_DOUBLE
      real(kind=DOUBLE), parameter :: w3 = 0.05272103660101520_DOUBLE
      real(kind=DOUBLE) :: ca, cb, d
      ca = 1.0_DOUBLE - 3.0_DOUBLE*a
      cb = 1.0_DOUBLE - 3.0_DOUBLE*b
      d  = 0.5_DOUBLE - c
      pts(:, 1) = 0.25_DOUBLE*(v1+v2+v3+v4)
      wts(1) = w0 * vol
      pts(:, 2) = a*v1 + a*v2 + a*v3 + ca*v4
      pts(:, 3) = a*v1 + a*v2 + ca*v3 + a*v4
      pts(:, 4) = a*v1 + ca*v2 + a*v3 + a*v4
      pts(:, 5) = ca*v1 + a*v2 + a*v3 + a*v4
      wts(2:5) = w1 * vol
      pts(:, 6) = b*v1 + b*v2 + b*v3 + cb*v4
      pts(:, 7) = b*v1 + b*v2 + cb*v3 + b*v4
      pts(:, 8) = b*v1 + cb*v2 + b*v3 + b*v4
      pts(:, 9) = cb*v1 + b*v2 + b*v3 + b*v4
      wts(6:9) = w2 * vol
      pts(:, 10) = c*v1 + c*v2 + d*v3 + d*v4
      pts(:, 11) = c*v1 + d*v2 + c*v3 + d*v4
      pts(:, 12) = c*v1 + d*v2 + d*v3 + c*v4
      pts(:, 13) = d*v1 + c*v2 + c*v3 + d*v4
      pts(:, 14) = d*v1 + c*v2 + d*v3 + c*v4
      pts(:, 15) = d*v1 + d*v2 + c*v3 + c*v4
      wts(10:15) = w3 * vol
    end block

  end select
end subroutine tet_rule

! Determinant of a 3x3 matrix
pure function det3(A) result(d)
  real(kind=DOUBLE), dimension(3, 3), intent(in) :: A
  real(kind=DOUBLE) :: d
  d = A(1,1)*(A(2,2)*A(3,3) - A(2,3)*A(3,2)) &
    - A(1,2)*(A(2,1)*A(3,3) - A(2,3)*A(3,1)) &
    + A(1,3)*(A(2,1)*A(3,2) - A(2,2)*A(3,1))
end function det3

! 1D Gauss-Legendre nodes and weights on [-1,1], n=1..5 points.
! An n-point rule is exact for polynomials up to degree 2n-1, so this
! alone (quad-face/hex-volume tensor-product rules only) comfortably
! covers every degree tested so far. The triangle/tet/prism/pyramid
! rules are separate, non-tensor-product constructions with their own
! degree ceiling: degree 5 for triangle/prism (tri_ref_rule), degree 5
! for tet/pyramid (tet_rule) -- see n_face_quad_pts/n_volume_quad_pts
! for the current per-shape degree each order actually gets, and
! tri_face_rule/tet_rule's own case-default comments for what happens
! past that (silent reuse of the highest verified rule, not a hard
! error).
subroutine gauss1d(order, ng, xi, w)
  integer(kind=ENTIER), intent(in)  :: order
  integer(kind=ENTIER), intent(out) :: ng
  real(kind=DOUBLE), dimension(5), intent(out) :: xi, w

  real(kind=DOUBLE), parameter :: s3 = 1.0_DOUBLE / sqrt(3.0_DOUBLE)
  real(kind=DOUBLE), parameter :: s35 = sqrt(3.0_DOUBLE / 5.0_DOUBLE)
  ! 4-point: nodes ±sqrt((3∓2*sqrt(6/5))/7), standard A&S 25.4.30
  real(kind=DOUBLE), parameter :: x4a = 0.3399810435848563_DOUBLE
  real(kind=DOUBLE), parameter :: x4b = 0.8611363115940526_DOUBLE
  real(kind=DOUBLE), parameter :: w4a = 0.6521451548625461_DOUBLE
  real(kind=DOUBLE), parameter :: w4b = 0.3478548451374538_DOUBLE
  ! 5-point: nodes 0, ±(1/3)*sqrt(5∓2*sqrt(10/7)), standard A&S 25.4.30
  real(kind=DOUBLE), parameter :: x5a = 0.5384693101056831_DOUBLE
  real(kind=DOUBLE), parameter :: x5b = 0.9061798459386640_DOUBLE
  real(kind=DOUBLE), parameter :: w5c = 0.5688888888888889_DOUBLE
  real(kind=DOUBLE), parameter :: w5a = 0.4786286704993665_DOUBLE
  real(kind=DOUBLE), parameter :: w5b = 0.2369268850561891_DOUBLE

  select case (order)
  case (1)
    ng = 1; xi(1) = 0.0_DOUBLE; w(1) = 2.0_DOUBLE
  case (2)
    ng = 2
    xi(1) = -s3; xi(2) = s3
    w(1)  = 1.0_DOUBLE; w(2) = 1.0_DOUBLE
  case (3)
    ng = 3
    xi(1) = -s35; xi(2) = 0.0_DOUBLE; xi(3) = s35
    w(1)  = 5.0_DOUBLE/9.0_DOUBLE
    w(2)  = 8.0_DOUBLE/9.0_DOUBLE
    w(3)  = 5.0_DOUBLE/9.0_DOUBLE
  case (4)
    ng = 4
    xi(1) = -x4b; xi(2) = -x4a; xi(3) = x4a; xi(4) = x4b
    w(1)  =  w4b; w(2)  =  w4a; w(3)  = w4a; w(4)  = w4b
  case default   ! order >= 5 → 5-point rule
    ng = 5
    xi(1) = -x5b; xi(2) = -x5a; xi(3) = 0.0_DOUBLE; xi(4) = x5a; xi(5) = x5b
    w(1)  =  w5b; w(2)  =  w5a; w(3)  = w5c;        w(4)  = w5a; w(5)  = w5b
  end select
end subroutine gauss1d

! Triangle reference Gauss rule in barycentric coords (L1,L2,L3)
! w_tri are normalized so sum(w_tri) = 1. Same underlying rules as
! tri_face_rule (kept as a separate barycentric-table routine for
! prism_rule's tensor-product use) -- see tri_face_rule for the
! degree-4/5/6 rules' verification note.
subroutine tri_ref_rule(order, n, L, w)
  integer(kind=ENTIER), intent(in)  :: order
  integer(kind=ENTIER), intent(out) :: n
  real(kind=DOUBLE), dimension(3, 12), intent(out) :: L
  real(kind=DOUBLE), dimension(12),    intent(out) :: w

  select case (order)
  case (1)
    n = 1
    L(:, 1) = [1.0_DOUBLE/3, 1.0_DOUBLE/3, 1.0_DOUBLE/3]
    w(1) = 1.0_DOUBLE
  case (2)
    n = 3
    L(:, 1) = [2.0_DOUBLE/3, 1.0_DOUBLE/6, 1.0_DOUBLE/6]
    L(:, 2) = [1.0_DOUBLE/6, 2.0_DOUBLE/3, 1.0_DOUBLE/6]
    L(:, 3) = [1.0_DOUBLE/6, 1.0_DOUBLE/6, 2.0_DOUBLE/3]
    w(1:3) = 1.0_DOUBLE/3
  case (3)
    n = 4
    L(:, 1) = [1.0_DOUBLE/3, 1.0_DOUBLE/3, 1.0_DOUBLE/3]
    L(:, 2) = [3.0_DOUBLE/5, 1.0_DOUBLE/5, 1.0_DOUBLE/5]
    L(:, 3) = [1.0_DOUBLE/5, 3.0_DOUBLE/5, 1.0_DOUBLE/5]
    L(:, 4) = [1.0_DOUBLE/5, 1.0_DOUBLE/5, 3.0_DOUBLE/5]
    w(1)   = -27.0_DOUBLE/48
    w(2:4) =  25.0_DOUBLE/48
  case (4)
    n = 6
    block
      real(kind=DOUBLE), parameter :: a1 = 0.445948490915965_DOUBLE
      real(kind=DOUBLE), parameter :: b1 = 0.108103018168070_DOUBLE
      real(kind=DOUBLE), parameter :: w1 = 0.223381589678011_DOUBLE
      real(kind=DOUBLE), parameter :: a2 = 0.091576213509771_DOUBLE
      real(kind=DOUBLE), parameter :: b2 = 0.816847572980459_DOUBLE
      real(kind=DOUBLE), parameter :: w2 = 0.109951743655322_DOUBLE
      L(:, 1) = [a1, a1, b1]; L(:, 2) = [a1, b1, a1]; L(:, 3) = [b1, a1, a1]
      w(1:3) = w1
      L(:, 4) = [a2, a2, b2]; L(:, 5) = [a2, b2, a2]; L(:, 6) = [b2, a2, a2]
      w(4:6) = w2
    end block
  case (5)
    n = 7
    block
      real(kind=DOUBLE), parameter :: w0 = 0.225_DOUBLE
      real(kind=DOUBLE), parameter :: a1 = 0.470142064105115_DOUBLE
      real(kind=DOUBLE), parameter :: b1 = 0.059715871789770_DOUBLE
      real(kind=DOUBLE), parameter :: w1 = 0.132394152788506_DOUBLE
      real(kind=DOUBLE), parameter :: a2 = 0.101286507323456_DOUBLE
      real(kind=DOUBLE), parameter :: b2 = 0.797426985353087_DOUBLE
      real(kind=DOUBLE), parameter :: w2 = 0.125939180544827_DOUBLE
      L(:, 1) = [1.0_DOUBLE/3, 1.0_DOUBLE/3, 1.0_DOUBLE/3]
      w(1) = w0
      L(:, 2) = [a1, a1, b1]; L(:, 3) = [a1, b1, a1]; L(:, 4) = [b1, a1, a1]
      w(2:4) = w1
      L(:, 5) = [a2, a2, b2]; L(:, 6) = [a2, b2, a2]; L(:, 7) = [b2, a2, a2]
      w(5:7) = w2
    end block
  case default   ! order >= 6: 12-pt Dunavant degree-6 rule, see
    ! tri_face_rule's case default for the derivation/verification note.
    n = 12
    block
      real(kind=DOUBLE), parameter :: a1 = 0.2492867451709104_DOUBLE
      real(kind=DOUBLE), parameter :: w1 = 0.1167862757263794_DOUBLE
      real(kind=DOUBLE), parameter :: a2 = 0.06308901449150223_DOUBLE
      real(kind=DOUBLE), parameter :: w2 = 0.05084490637020682_DOUBLE
      real(kind=DOUBLE), parameter :: a3 = 0.3103524510337844_DOUBLE
      real(kind=DOUBLE), parameter :: b3 = 0.05314504984481695_DOUBLE
      real(kind=DOUBLE), parameter :: w3 = 0.08285107561837358_DOUBLE
      real(kind=DOUBLE) :: c1, c2, c3
      c1 = 1.0_DOUBLE - 2.0_DOUBLE*a1
      c2 = 1.0_DOUBLE - 2.0_DOUBLE*a2
      c3 = 1.0_DOUBLE - a3 - b3
      L(:, 1) = [a1, a1, c1]; L(:, 2) = [a1, c1, a1]; L(:, 3) = [c1, a1, a1]
      w(1:3) = w1
      L(:, 4) = [a2, a2, c2]; L(:, 5) = [a2, c2, a2]; L(:, 6) = [c2, a2, a2]
      w(4:6) = w2
      L(:, 7)  = [a3, b3, c3]; L(:, 8)  = [a3, c3, b3]
      L(:, 9)  = [b3, a3, c3]; L(:, 10) = [b3, c3, a3]
      L(:, 11) = [c3, a3, b3]; L(:, 12) = [c3, b3, a3]
      w(7:12) = w3
    end block
  end select
end subroutine tri_ref_rule
  
end module silvia_base_module
