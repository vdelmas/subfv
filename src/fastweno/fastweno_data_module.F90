module fastweno_data_module
  use precision_module
  implicit none

  real(kind=DOUBLE), parameter :: pi = 4.0_DOUBLE*atan(1.0_DOUBLE)
  integer(kind=ENTIER), parameter :: MAX_BC = 20

  !Mesh
  character(len=255) :: meshfile_path = "", meshfile = ""
  integer(kind=ENTIER) :: ndim = 3   ! 2 for a native 2D mesh (.cgns, cell_dim = 2) : volume = area, faces = edges
  logical :: boundary_2d = .FALSE.
  ! overlap of the ParMETIS subdomains (.cgns meshes), in layers of vertex neighbours. 0 : degree + 2. The stencils reach
  ! degree layers : with fewer the solution silently depends on the number of ranks, hence the stop below max(2, degree)
  integer(kind=ENTIER) :: ghost_layers = 0

  !Boundary conditions
  integer(kind=ENTIER) :: n_bc = 0
  character(len=255), dimension(MAX_BC) :: bc_name = "", bc_type = ""
  real(kind=DOUBLE), dimension(5, MAX_BC) :: bc_val = 0.0_DOUBLE
  integer(kind=ENTIER), dimension(MAX_BC) :: bc_id = 0
  integer(kind=ENTIER), parameter :: BC_WALL = 0, BC_FREESTREAM = 1, BC_OUTFLOWSUPERSONIC = 2, BC_EXACT = 3

  !Physics and time
  real(kind=DOUBLE) :: gamma = 1.4_DOUBLE, cfl = 0.9_DOUBLE, tmax = 1.0_DOUBLE
  real(kind=DOUBLE) :: dt_fixed = -1.0_DOUBLE  ! > 0 : imposed time step
  integer(kind=ENTIER) :: n_max_iter = 100000000, n_iter_print = 100, n_iter_write_sol = 0
  logical :: write_vtu = .TRUE.

  !Reconstruction
  ! 'o1'     : cell averages
  ! 'linear' : central stencil of degree r, no limiter
  ! 'cweno'  : CWENO of Dumbser, Boscheri, Semplice, Russo 2017 (central degree r + one directional P1 per face)
  ! 'cwenoz' : the same with the CWENOZ weights of Tsoutsanis & Dumbser ; not homogeneous in the solution,
  !            inactive when the variables are O(1)
  ! 'weno'   : central + one directional stencil per face, all of degree r, all computed per cell
  ! 'crown'  : one stencil per cell, used by its central cell and its last layer
  ! 'node'   : one stencil per vertex, used by the cells touching the vertex
  ! 'cnode'  : node, each stencil being a CWENO pair : its polynomial of degree r and a P1 on the ring of the vertex
  integer(kind=ENTIER) :: degree = 2, nrk = 0   ! nrk : 3 = SSPRK(3,3), 10 = SSPRK(10,4), 0 = 3 up to P2, 10 above
  character(len=255) :: recon = "o1"
  logical :: node_p1 = .FALSE.     ! set by recon = 'cnode'
  integer(kind=ENTIER) :: recon_id = 0
  integer(kind=ENTIER), parameter :: RECON_O1 = 0, RECON_LINEAR = 1, RECON_CWENOZ = 2, RECON_WENO = 3, &
    RECON_CROWN = 4, RECON_NODE = 5, RECON_CWENO = 6
  integer(kind=ENTIER) :: n_layers = 0          ! crown : face layers of the stencil, 0 = degree
  integer(kind=ENTIER) :: n_stencil_min = 0     ! crown, node : a layer is added below this size, 0 = 3K/2, 2K
  real(kind=DOUBLE) :: ls_power = 0.0_DOUBLE    ! least-squares weight 1/d^ls_power
  ! eps of the weights 1/(eps + OI)^b_weno. eps_local : eps = (scale of the variable in the cell)^2 (h_c/L)^2, L size of the
  ! domain ; it is homogeneous to OI and O(h^2), so the central weight is not lost where a gradient vanishes (OI = O(h^4)).
  ! Otherwise the constant eps_weno.
  logical :: eps_local = .TRUE.
  real(kind=DOUBLE) :: eps_weno = 1e-14_DOUBLE
  integer(kind=ENTIER) :: b_weno = 4
  real(kind=DOUBLE) :: lambda_center = 1e5_DOUBLE ! linear weight of the central stencil (1 for the others)
  logical :: oi_ref_tet = .FALSE.   ! cweno : indicator integrated over the reference tetrahedron, as published (tets only)
  logical :: sector_interp = .FALSE. ! cweno : P1 sectors of exactly 4 cells, as published, instead of least squares on 7
  logical :: oi_per_cell = .FALSE.  ! crown, node : indicator of P_s in each served cell instead of one per stencil

  !Init
  logical :: init_uniform = .FALSE., init_1drp = .FALSE., init_isentropic_vortex = .FALSE., &
    init_wave = .FALSE., init_dmr = .FALSE., init_spherical = .FALSE., init_sedov = .FALSE.
  real(kind=DOUBLE) :: vortex_vel(3) = 0.0_DOUBLE   ! convection velocity of the vortex
  real(kind=DOUBLE), dimension(5) :: sol_uniform = (/1.0_DOUBLE, 0.0_DOUBLE, 0.0_DOUBLE, 0.0_DOUBLE, 1.0_DOUBLE/)
  real(kind=DOUBLE), dimension(5) :: sol_w_1drp_l = (/1.0_DOUBLE, 0.0_DOUBLE, 0.0_DOUBLE, 0.0_DOUBLE, 1.0_DOUBLE/)
  real(kind=DOUBLE), dimension(5) :: sol_w_1drp_r = (/0.125_DOUBLE, 0.0_DOUBLE, 0.0_DOUBLE, 0.0_DOUBLE, 0.1_DOUBLE/)
  real(kind=DOUBLE) :: x1drp = 0.5_DOUBLE, r_spherical = 0.4_DOUBLE
  real(kind=DOUBLE) :: e_sedov = 0.851072_DOUBLE, p_sedov = 1e-6_DOUBLE, r_sedov = 0.0_DOUBLE

contains
  subroutine read_input_parameters(filename)
    use mesh_module, only: part_ghost_layers
    implicit none

    character(len=*), intent(in) :: filename
    integer(kind=ENTIER) :: funit, i

    namelist /INPUT_PARAM/ meshfile_path, meshfile, boundary_2d, ghost_layers, &
      n_bc, bc_name, bc_type, bc_val, &
      gamma, cfl, tmax, dt_fixed, n_max_iter, n_iter_print, n_iter_write_sol, write_vtu, &
      recon, degree, nrk, n_layers, n_stencil_min, ls_power, eps_local, eps_weno, b_weno, lambda_center, oi_per_cell, oi_ref_tet, &
      sector_interp, &
      init_uniform, sol_uniform, init_1drp, sol_w_1drp_l, sol_w_1drp_r, x1drp, &
      init_isentropic_vortex, vortex_vel, init_wave, init_dmr, init_spherical, r_spherical, &
      init_sedov, e_sedov, p_sedov, r_sedov

    open (newunit=funit, file=trim(adjustl(filename)), status="old")
    read (nml=INPUT_PARAM, unit=funit)
    close (unit=funit)
    if (degree < 1 .or. degree > 6) then
      print *, "ERROR: degree must be 1..6, got", degree
      error stop
    end if
    if (ghost_layers <= 0) ghost_layers = degree + 2
    if (ghost_layers < max(2, degree) .and. trim(adjustl(recon)) /= "o1") then
      print *, "ERROR: ghost_layers must be at least max(2, degree) =", max(2, degree), ", got", ghost_layers
      error stop
    end if
    part_ghost_layers = ghost_layers

    do i = 1, n_bc
      select case (trim(adjustl(bc_type(i))))
      case ("wall");              bc_id(i) = BC_WALL
      case ("freestream");        bc_id(i) = BC_FREESTREAM
      case ("outflowsupersonic"); bc_id(i) = BC_OUTFLOWSUPERSONIC
      case ("exact");             bc_id(i) = BC_EXACT
      case default
        print *, "ERROR: bc_type unrecognized for BC ", i, ": '", trim(bc_type(i)), "'"
        error stop
      end select
    end do

    select case (trim(adjustl(recon)))
    case ("o1");     recon_id = RECON_O1
    case ("linear"); recon_id = RECON_LINEAR
    case ("cwenoz"); recon_id = RECON_CWENOZ
    case ("cweno");  recon_id = RECON_CWENO
    case ("weno");   recon_id = RECON_WENO
    case ("crown");  recon_id = RECON_CROWN
    case ("node");   recon_id = RECON_NODE
    case ("cnode");  recon_id = RECON_NODE; node_p1 = .TRUE.
    case default
      print *, "ERROR: recon unrecognized: '", trim(recon), "'"
      error stop
    end select
    if (node_p1 .and. oi_per_cell) then
      print *, "ERROR: oi_per_cell is not available with recon = 'cnode'"
      error stop
    end if
  end subroutine read_input_parameters

  ! monomials of degree 1 to deg
  pure integer(kind=ENTIER) function n_monomials(deg)
    integer(kind=ENTIER), intent(in) :: deg
    n_monomials = merge((deg + 1)*(deg + 2)/2, (deg + 1)*(deg + 2)*(deg + 3)/6, ndim == 2) - 1
  end function n_monomials

  ! called once ndim is known
  subroutine set_defaults()
    implicit none
    integer(kind=ENTIER) :: k
    k = n_monomials(degree)
    if (n_layers <= 0) n_layers = degree
    if (n_stencil_min <= 0) n_stencil_min = merge(2*k, (3*k + 1)/2, recon_id == RECON_NODE)
    if (nrk <= 0) nrk = merge(3, 10, degree <= 2)
  end subroutine set_defaults
end module fastweno_data_module
