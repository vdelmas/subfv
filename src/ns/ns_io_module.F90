module ns_io_module
  use mpi_module
  use precision_module
  use mesh_module
  implicit none
  ! residual.dat cols 9-10: RMS over cells of the density flux balance, and its ratio to the first written value
  ! cols 11-12: area-weighted RMS change of wall Cp and q per iteration (see wall_residual)
  real(kind=DOUBLE), save :: res_ncells = 1.0_DOUBLE, res_rho0 = -1.0_DOUBLE

contains
  subroutine write_sol(mesh, sol, delta_sol, grad, vp, h_p, mat_h_p, me, iaff)
    use ns_global_data_module
    implicit none

    type(mesh_type), intent(in) :: mesh
    real(kind=DOUBLE), dimension(5, mesh%n_elems), intent(in) :: sol, delta_sol
    integer(kind=ENTIER), intent(in) :: me, iaff

    real(kind=DOUBLE), dimension(:, :, :), intent(inout) :: grad
    real(kind=DOUBLE), dimension(3, mesh%n_vert), intent(inout) :: vp
    real(kind=DOUBLE), dimension(mesh%n_vert), intent(inout) :: h_p
    real(kind=DOUBLE), dimension(3, 3, mesh%n_vert), intent(in) :: mat_h_p

    character(len=255) :: iaff_str, me_str

    write (me_str, *) me
    write (iaff_str, *) iaff
    call write_sol_vtu(mesh, &
      trim(adjustl(me_str))//"_output_"//trim(adjustl(iaff_str))//".vtu", &
      sol, delta_sol, grad, vp, h_p, mat_h_p)
    call write_sol_meta_pvtu("output_"//trim(adjustl(iaff_str))//".pvtu", iaff_str)

    if (plot_solution_dat) call write_sol_dat(mesh, &
      "output_"//trim(adjustl(iaff_str))//".dat", sol)

    if (compute_coeffs) then
      call write_sol_meta_pvtu_coeffs("coeffs_"//trim(adjustl(iaff_str))//".pvtu", &
        iaff_str)
      call write_coeffs_vtu(mesh, &
        trim(adjustl(me_str))//"_coeffs_"//trim(adjustl(iaff_str))//".vtu", sol)
    end if

    if( write_cell_size ) then
      call write_cell_size_dat("cell_sizes_"//trim(adjustl(iaff_str))//".dat", &
        mesh, sol, grad)
      !call write_cell_size_mmg("cell_sizes_"//trim(adjustl(iaff_str))//".sol", &
      !  mesh, sol, grad, all_nodal_grad)
    end if

    if( me == 0 ) print *, "[+] Sol written ", iaff
  end subroutine write_sol

  subroutine write_sol_dat(mesh, filename, sol)
    use mpi
    use ns_global_data_module
    use ns_euler_exact_sol_module, only: sol_isentropic_vortex
    use ns_euler_primitives_module, only: conserv_to_primit
    implicit none

    type(mesh_type), intent(in) :: mesh
    real(kind=DOUBLE), dimension(5, mesh%n_elems), intent(in) :: sol
    character(len=*) :: filename

    integer(kind=ENTIER) :: i, vtkout
    integer(kind=ENTIER) :: me, num_procs, mpi_ierr, idproc
    real(kind=DOUBLE), dimension(5) :: w


    call MPI_COMM_SIZE(MPI_COMM_WORLD, num_procs, mpi_ierr)
    call MPI_COMM_RANK(MPI_COMM_WORLD, me, mpi_ierr)

    if( me == 0 ) then
      open (newunit=vtkout, file=trim(adjustl(filename)), status="unknown")
      write(vtkout, *) ""
      close(vtkout)
    end if

    do idproc=1, num_procs
      if( me == idproc - 1 ) then
        open (newunit=vtkout, file=trim(adjustl(filename)), position="append")
        do i = 1, mesh%n_elems
          if (.not. mesh%elem(i)%is_ghost) then
            if ((mesh%elem(i)%coord(1) < xmax_dat .and. &
              mesh%elem(i)%coord(1) > xmin_dat) .and. &
              (mesh%elem(i)%coord(2) < ymax_dat .and. &
              mesh%elem(i)%coord(2) > ymin_dat) .and. &
              (mesh%elem(i)%coord(3) < zmax_dat .and. &
              mesh%elem(i)%coord(3) > zmin_dat)) then

              w = conserv_to_primit(sol(:, i))
              write (vtkout, *) mesh%elem(i)%coord, sol(:, i), w(:)
            end if
          end if
        end do
        close (vtkout)
      end if
      call mpi_barrier(mpi_comm_world, mpi_ierr)
    end do
  end subroutine write_sol_dat

  ! Cp and wall heat flux q (as applied by the solver) on the faces of boundary tag coeffs_surf;
  ! q (and q_old) are left at zero when with_q is false
  subroutine compute_wall_coeffs(mesh, sol, with_q, n_bdy_faces, face_ids, cp, q, q_old)
    use ns_global_data_module, only: coeffs_surf, pinf, rhoinf, vinf
    use mpi
    use ns_euler_primitives_module, only: conserv_to_primit, temp_u
    use ns_diffusion_module, only: build_diff_nodal_system, kappa
    use ns_vectorial_diffusion_module, only: compute_mu
    use linear_solver_module, only: inv_lapack, tensor_product
    implicit none
    type(mesh_type), intent(in) :: mesh
    real(kind=DOUBLE), dimension(5, mesh%n_elems), intent(in) :: sol
    logical, intent(in) :: with_q
    integer(kind=ENTIER), intent(out) :: n_bdy_faces
    integer(kind=ENTIER), dimension(:), allocatable, intent(out) :: face_ids
    real(kind=DOUBLE), dimension(:), allocatable, intent(out) :: cp, q, q_old

    integer(kind=ENTIER) :: i, j, k
    integer(kind=ENTIER) :: id_elem, id_face, id_sub_face, id_vert
    integer(kind=ENTIER) :: id_sub_elem, id_sub_elem_loc, id_sub_face_k_loc
    integer(kind=ENTIER) :: id_elem_k, id_face_k, id_sub_face_k, id_sub_elem_k
    real(kind=DOUBLE), dimension(5) :: w
    integer(kind=ENTIER) :: nsfn, nsen
    real(kind=DOUBLE), dimension(:, :), allocatable :: N, S, S_tilde
    real(kind=DOUBLE), dimension(:), allocatable :: B, Tf, Te, mu_arr
    real(kind=DOUBLE), dimension(3) :: qpc, qpc_old, nsk
    real(kind=DOUBLE), dimension(3, 3) :: mat
    real(kind=DOUBLE) :: kap, mu0c
    integer(kind=ENTIER) :: num_procs, mpi_ierr

    !Get the face ids from the boundary coeffs_surf
    n_bdy_faces = 0
    do i = 1, mesh%n_faces
      if (-mesh%face(i)%right_neigh == coeffs_surf) n_bdy_faces = n_bdy_faces + 1
    end do
    allocate (face_ids(n_bdy_faces))
    n_bdy_faces = 0
    do i = 1, mesh%n_faces
      if (-mesh%face(i)%right_neigh == coeffs_surf) then
        n_bdy_faces = n_bdy_faces + 1
        face_ids(n_bdy_faces) = i
      end if
    end do

    allocate (cp(n_bdy_faces))
    !Compute Cp for the face
    do i = 1, n_bdy_faces
      id_face = face_ids(i)
      id_elem = mesh%face(id_face)%left_neigh
      w = conserv_to_primit(sol(:, id_elem))
      cp(i) = (w(5) - pinf)/(0.5_DOUBLE*rhoinf*vinf**2)
    end do

    allocate (q(n_bdy_faces), q_old(n_bdy_faces))
    q = 0.0_DOUBLE
    q_old = 0.0_DOUBLE
    if (.not. with_q) return

    ! meme mu (et kappa de la table si eos_type /= 0) que le solveur
    allocate (mu_arr(mesh%n_elems))
    call MPI_COMM_SIZE(MPI_COMM_WORLD, num_procs, mpi_ierr)
    call compute_mu(mesh, sol, num_procs, mu_arr, mu0c)

    !Compute Q for the subfaces
    ! q = flux applied by the solver (build_diff_nodal_system): sub-face area/normal, side sign.
    ! q_old = former export (unsigned face%norm + mat^-1), kept one campaign for traceability.
    do i = 1, n_bdy_faces
      id_face = face_ids(i)
      id_elem = mesh%face(id_face)%left_neigh
      do j = 1, mesh%face(id_face)%n_sub_faces
        id_sub_face = mesh%face(id_face)%sub_face(j)
        id_vert = mesh%sub_face(id_sub_face)%mesh_vert
        id_sub_elem = mesh%sub_face(id_sub_face)%left_sub_elem_neigh
        id_sub_elem_loc = mesh%sub_elem(id_sub_elem)%id_loc_around_node

        nsfn = mesh%vert(id_vert)%n_sub_faces_neigh
        nsen = mesh%vert(id_vert)%n_sub_elems_neigh

        allocate (N(nsfn, nsfn))
        N = 0.0_DOUBLE
        allocate (S(nsfn, nsen))
        S = 0.0_DOUBLE
        allocate (S_tilde(nsfn, nsen))
        S_tilde = 0.0_DOUBLE
        allocate (B(nsfn))
        B = 0.0_DOUBLE

        allocate (Te(nsen))
        Te = 0.0_DOUBLE
        allocate (Tf(nsfn))
        Tf = 0.0_DOUBLE

        call build_diff_nodal_system(mesh, id_vert, N, S, S_tilde, B, mu_arr)
        call inv_lapack(nsfn, N)

        do k = 1, mesh%vert(id_vert)%n_sub_elems_neigh
          id_sub_elem_k = mesh%vert(id_vert)%sub_elem_neigh(k)
          id_elem_k = mesh%sub_elem(id_sub_elem_k)%mesh_elem
          Te(k) = temp_u(sol(:, id_elem_k))
        end do

        Tf = matmul(N, matmul(S, Te) + B)

        mat = 0.0_DOUBLE
        qpc = 0.0_DOUBLE
        qpc_old = 0.0_DOUBLE
        do k = 1, mesh%sub_elem(id_sub_elem)%n_sub_faces
          id_sub_face_k = mesh%sub_elem(id_sub_elem)%sub_face(k)
          id_face_k = mesh%sub_face(id_sub_face_k)%mesh_face
          id_sub_face_k_loc = mesh%sub_face(id_sub_face_k)%id_loc_around_node

          kap = kappa(mu_arr(id_elem), id_elem)

          ! outward normal of the sub-elem, as in build_diff_nodal_system
          nsk = mesh%sub_face(id_sub_face_k)%norm
          if (mesh%sub_face(id_sub_face_k)%left_sub_elem_neigh /= id_sub_elem) nsk = -nsk
          qpc = qpc - kap*(Tf(id_sub_face_k_loc) - Te(id_sub_elem_loc))*nsk &
            *mesh%sub_face(id_sub_face_k)%area/mesh%sub_elem(id_sub_elem)%volume
          qpc_old = qpc_old - kap*(Tf(id_sub_face_k_loc) - Te(id_sub_elem_loc))*mesh%face(id_face_k)%norm &
            *mesh%sub_face(id_sub_face_k)%area/mesh%sub_elem(id_sub_elem)%volume
          mat = mat + tensor_product(mesh%face(id_face_k)%norm, mesh%face(id_face_k)%norm)
        end do

        ! no mat^-1 on q: the solver does not apply it (it stays on q_old only)
        call inv_lapack(3, mat)
        qpc_old = matmul(mat, qpc_old)
        q(i) = q(i) + mesh%sub_face(id_sub_face)%area*dot_product(qpc, mesh%sub_face(id_sub_face)%norm)
        q_old(i) = q_old(i) + mesh%sub_face(id_sub_face)%area*dot_product(qpc_old, mesh%face(id_face)%norm)
        deallocate (N, S, S_tilde, B, Te, Tf)
      end do
    end do
  end subroutine compute_wall_coeffs

  ! area-weighted RMS change of Cp and q on the coeffs_surf wall since the previous call, per iteration
  ! (divided by n_iter); zero at the first call. Collective: every rank must call it.
  subroutine wall_residual(mesh, sol, with_q, n_iter, rcp, rq)
    use mpi
    implicit none
    type(mesh_type), intent(in) :: mesh
    real(kind=DOUBLE), dimension(5, mesh%n_elems), intent(in) :: sol
    logical, intent(in) :: with_q
    integer(kind=ENTIER), intent(in) :: n_iter
    real(kind=DOUBLE), intent(out) :: rcp, rq
    real(kind=DOUBLE), dimension(:), allocatable, save :: cp_prev, q_prev
    integer(kind=ENTIER) :: n_bdy_faces, i, mpi_ierr
    integer(kind=ENTIER), dimension(:), allocatable :: face_ids
    real(kind=DOUBLE), dimension(:), allocatable :: cp, q, q_old
    real(kind=DOUBLE), dimension(4) :: acc
    real(kind=DOUBLE) :: a

    call compute_wall_coeffs(mesh, sol, with_q, n_bdy_faces, face_ids, cp, q, q_old)
    rcp = 0.0_DOUBLE; rq = 0.0_DOUBLE
    if (allocated(cp_prev)) then
      acc = 0.0_DOUBLE
      do i = 1, n_bdy_faces
        if (mesh%elem(mesh%face(face_ids(i))%left_neigh)%is_ghost) cycle
        a = mesh%face(face_ids(i))%area
        acc = acc + a*[(cp(i) - cp_prev(i))**2, cp(i)**2, (q(i) - q_prev(i))**2, q(i)**2]
      end do
      call MPI_ALLREDUCE(MPI_IN_PLACE, acc, 4, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD, mpi_ierr)
      if (acc(2) > 0.0_DOUBLE) rcp = sqrt(acc(1)/acc(2))/n_iter
      if (acc(4) > 0.0_DOUBLE) rq = sqrt(acc(3)/acc(4))/n_iter
    end if
    if (allocated(cp_prev)) deallocate(cp_prev, q_prev)
    allocate(cp_prev(n_bdy_faces), q_prev(n_bdy_faces))
    cp_prev = cp; q_prev = q
  end subroutine wall_residual

  ! viscous force per unit area exerted by the fluid on each coeffs_surf face: tau = solver blocks (mu0corr),
  ! tau_spc = -S_pc n (S_pc from the same sub-face velocities V_pcf); zero without diffusion
  subroutine compute_wall_friction(mesh, sol, n_bdy_faces, face_ids, tau, tau_spc)
    use ns_global_data_module, only: activate_diffusion
    use mpi
    use ns_vectorial_diffusion_module, only: build_momentum_diff_nodal_system, compute_mu
    use linear_solver_module, only: eye3, tensor_product_3
    implicit none
    type(mesh_type), intent(in) :: mesh
    real(kind=DOUBLE), dimension(5, mesh%n_elems), intent(in) :: sol
    integer(kind=ENTIER), intent(in) :: n_bdy_faces
    integer(kind=ENTIER), dimension(n_bdy_faces), intent(in) :: face_ids
    real(kind=DOUBLE), dimension(3, n_bdy_faces), intent(out) :: tau, tau_spc

    integer(kind=ENTIER) :: i, j, k, l, id_face, isw, iv, isec, iec, nsfn, nsen, isf, isf_loc
    integer(kind=ENTIER) :: isw_loc, info, num_procs, mpi_ierr
    real(kind=DOUBLE), dimension(:, :), allocatable :: N, S, S_tilde_T
    real(kind=DOUBLE), dimension(:), allocatable :: B, Ve, Vf, mu_arr
    integer(kind=ENTIER), dimension(:), allocatable :: ipiv
    real(kind=DOUBLE), dimension(3, 3) :: Spc, tp
    real(kind=DOUBLE), dimension(3) :: nw, nl, dV, F
    real(kind=DOUBLE) :: mu0c, mu_c, vol

    tau = 0.0_DOUBLE; tau_spc = 0.0_DOUBLE
    if (.not. activate_diffusion) return
    allocate (mu_arr(mesh%n_elems))
    call MPI_COMM_SIZE(MPI_COMM_WORLD, num_procs, mpi_ierr)
    call compute_mu(mesh, sol, num_procs, mu_arr, mu0c)

    do i = 1, n_bdy_faces
      id_face = face_ids(i)
      do j = 1, mesh%face(id_face)%n_sub_faces
        isw = mesh%face(id_face)%sub_face(j)
        iv = mesh%sub_face(isw)%mesh_vert
        isec = mesh%sub_face(isw)%left_sub_elem_neigh
        iec = mesh%sub_elem(isec)%mesh_elem
        isw_loc = mesh%sub_face(isw)%id_loc_around_node
        nsfn = mesh%vert(iv)%n_sub_faces_neigh
        nsen = mesh%vert(iv)%n_sub_elems_neigh
        allocate (N(3*nsfn, 3*nsfn), S(3*nsfn, 3*nsen), S_tilde_T(3*nsen, 3*nsfn), B(3*nsfn), &
          Ve(3*nsen), Vf(3*nsfn), ipiv(3*nsfn))
        call build_momentum_diff_nodal_system(mesh, mu_arr, iv, N, S, S_tilde_T, B, mu0c)
        do k = 1, nsen
          l = mesh%sub_elem(mesh%vert(iv)%sub_elem_neigh(k))%mesh_elem
          Ve(3*(k-1)+1:3*k) = sol(2:4, l)/sol(1, l)
        end do
        ! sub-face velocities, as in the solver: V_f = N^-1 (S V_e + B)
        Vf = matmul(S, Ve) + B
        call dgesv(3*nsfn, 1, N, 3*nsfn, ipiv, Vf, 3*nsfn, info)
        if (info /= 0) Vf = 0.0_DOUBLE

        ! force on the cell through the wall sub-face, solver blocks: sum_l blc(w,l) (V_l - V_c)
        mu_c = mu_arr(iec); vol = mesh%sub_elem(isec)%volume
        nw = mesh%sub_face(isw)%norm
        F = 0.0_DOUBLE; Spc = 0.0_DOUBLE
        k = mesh%sub_elem(isec)%id_loc_around_node
        do l = 1, mesh%sub_elem(isec)%n_sub_faces
          isf = mesh%sub_elem(isec)%sub_face(l)
          isf_loc = mesh%sub_face(isf)%id_loc_around_node
          nl = mesh%sub_face(isf)%norm
          if (mesh%sub_face(isf)%left_sub_elem_neigh /= isec) nl = -nl
          dV = Vf(3*(isf_loc-1)+1:3*isf_loc) - Ve(3*(k-1)+1:3*k)
          tp = tensor_product_3(nl, nw)
          F = F + mesh%sub_face(isw)%area*mesh%sub_face(isf)%area/vol &
            *matmul(mu_c*dot_product(nw, nl)*eye3 + (mu_c - mu0c)*tp &
            + (mu0c - (2.0_DOUBLE/3.0_DOUBLE)*mu_c)*transpose(tp), dV)
          tp = tensor_product_3(dV, nl)
          Spc = Spc + mesh%sub_face(isf)%area*(tp + transpose(tp) &
            - (2.0_DOUBLE/3.0_DOUBLE)*dot_product(dV, nl)*eye3)
        end do
        Spc = Spc*mu_c/vol
        tau(:, i) = tau(:, i) - F
        tau_spc(:, i) = tau_spc(:, i) - mesh%sub_face(isw)%area*matmul(Spc, nw)
        deallocate (N, S, S_tilde_T, B, Ve, Vf, ipiv)
      end do
      tau(:, i) = tau(:, i)/mesh%face(id_face)%area
      tau_spc(:, i) = tau_spc(:, i)/mesh%face(id_face)%area
    end do
  end subroutine compute_wall_friction

  subroutine write_coeffs_vtu(mesh, filename, sol)
    use ns_global_data_module, only: compute_coeffs, coeffs_surf, &
      pinf, rhoinf, vinf, T0, bc_val_T, use_sutherland, mu_p
    use mpi
    use mpi_module
    use ns_euler_primitives_module, only: conserv_to_primit, temp_u
    use ns_diffusion_module, only: build_diff_nodal_system, kappa
    use ns_vectorial_diffusion_module, only: compute_mu
    use linear_solver_module, only: inv_lapack, tensor_product
    implicit none

    type(mesh_type), intent(in) :: mesh
    character(len=*), intent(in) :: filename
    real(kind=DOUBLE), dimension(5, mesh%n_elems) :: sol

    integer(kind=ENTIER) :: fn
    integer(kind=ENTIER) :: i, j, k
    integer(kind=ENTIER) :: id_elem, id_face, id_sub_face, id_vert
    integer(kind=ENTIER) :: id_sub_elem, id_sub_elem_loc, id_sub_face_k_loc
    integer(kind=ENTIER) :: id_elem_k, id_face_k, id_sub_face_k, id_sub_elem_k
    integer(kind=ENTIER) :: n_bdy_faces
    real(kind=DOUBLE), dimension(5) :: w
    integer(kind=ENTIER), dimension(:), allocatable :: face_ids
    real(kind=DOUBLE), dimension(:), allocatable :: cp, q, q_old
    real(kind=DOUBLE), dimension(:, :), allocatable :: tau, tau_spc

    integer(kind=ENTIER) :: nsfn, nsen
    real(kind=DOUBLE), dimension(:, :), allocatable :: N, S, S_tilde
    real(kind=DOUBLE), dimension(:), allocatable :: B, Tf, Te, mu_arr
    real(kind=DOUBLE), dimension(3) :: qpc, qpc_old, nsk
    real(kind=DOUBLE), dimension(3, 3) :: mat
    real(kind=DOUBLE) :: kap, mu0c

    integer(kind=ENTIER), dimension(:), allocatable :: id_vert_no_ghost
    real(kind=DOUBLE) :: dmin, dmax
    integer(kind=ENTIER) :: me, num_procs, mpi_ierr, sm
    integer(kind=ENTIER) :: n_interior_elems, n_interior_vert

    call compute_wall_coeffs(mesh, sol, .true., n_bdy_faces, face_ids, cp, q, q_old)
    allocate (tau(3, n_bdy_faces), tau_spc(3, n_bdy_faces))
    call compute_wall_friction(mesh, sol, n_bdy_faces, face_ids, tau, tau_spc)

    !Write VTU Data
    call MPI_COMM_SIZE(MPI_COMM_WORLD, num_procs, mpi_ierr)
    call MPI_COMM_RANK(MPI_COMM_WORLD, me, mpi_ierr)

    allocate(id_vert_no_ghost(mesh%n_vert))
    id_vert_no_ghost = 0
    n_interior_vert = 0
    do i=1, mesh%n_vert
      if ( .not. mesh%vert(i)%is_ghost ) then
        n_interior_vert = n_interior_vert + 1
        id_vert_no_ghost(i) = n_interior_vert
      end if
    end do

    n_interior_elems = 0
    do i = 1, n_bdy_faces
      id_face = face_ids(i)
      if( .not. mesh%elem(mesh%face(id_face)%left_neigh)%is_ghost ) n_interior_elems = n_interior_elems + 1
    end do

    open(newunit=fn, file=trim(adjustl(filename)))

    write(fn, *) "<VTKFile type='UnstructuredGrid' version='1.0' &
      &byte_order='LittleEndian' header_type='UInt64'>"
    write(fn, *) "<UnstructuredGrid>\n<Piece NumberOfPoints='", n_interior_vert, &
      &"' NumberOfCells='", n_interior_elems, "'>"

    dmin = 1e100_DOUBLE
    dmax = -1e100_DOUBLE
    do i=1, mesh%n_vert
      if( .not. mesh%vert(i)%is_ghost ) then
        do j=1, 3
          if( mesh%vert(i)%coord(j) > dmax ) dmax = mesh%vert(i)%coord(j)
          if( mesh%vert(i)%coord(j) < dmin ) dmin = mesh%vert(i)%coord(j)
        end do
      end if
    end do

    write(fn, *) "<Points>"
    write(fn, *) " <DataArray type='Float64' Name='Points' NumberOfComponents='3' &
      & format='ascii' RangeMin='", dmin, "' RangeMax='", dmax, "'>"

    do i=1, mesh%n_vert
      if( .not. mesh%vert(i)%is_ghost ) then
        write(fn, *) mesh%vert(i)%coord(:)
      end if
    end do

    write(fn, *) "</DataArray>"
    write(fn, *) "</Points>"

    write(fn, *) "<Cells>"
    write(fn, *) "<DataArray type='Int64' Name='connectivity' format='ascii' &
      &RangeMin='0' RangeMax='", mesh%n_vert-1, "'>"
    do i = 1, n_bdy_faces
      id_face = face_ids(i)
      if( .not. mesh%elem(mesh%face(id_face)%left_neigh)%is_ghost ) then
        write(fn, *) id_vert_no_ghost(mesh%face(id_face)%vert) - 1
      end if
    end do
    write(fn, *) "</DataArray>"

    sm = 0
    do i = 1, n_bdy_faces
      id_face = face_ids(i)
      if( .not. mesh%elem(mesh%face(id_face)%left_neigh)%is_ghost ) then
        sm = sm + mesh%face(id_face)%n_vert
      end if
    end do

    write(fn, *) "<DataArray type='Int64' Name='offsets' format='ascii' &
      &RangeMin='", 0, "' RangeMax='", sm, "'>"

    sm = 0
    do i = 1, n_bdy_faces
      id_face = face_ids(i)
      if( .not. mesh%elem(mesh%face(id_face)%left_neigh)%is_ghost ) then
        sm = sm + mesh%face(id_face)%n_vert
        write(fn, *) sm
      end if
    end do

    write(fn, *) "</DataArray>"

    write(fn, *) "<DataArray type='UInt8' Name='types' format='ascii' &
      &RangeMin='3' RangeMax='7'>"

    do i = 1, n_bdy_faces
      id_face = face_ids(i)
      if( .not. mesh%elem(mesh%face(id_face)%left_neigh)%is_ghost ) then
        ! polygon (7), or line (3) for an edge of a native 2D mesh
        write(fn, *) merge(3, 7, mesh%face(id_face)%n_vert == 2)
      end if
    end do

    write(fn, *) "</DataArray>"
    write(fn, *) "</Cells>"

    write(fn, *) "<CellData>"

    write(fn, *) "<DataArray type='Float64' Name='Centroid' format='ascii' NumberOfComponents='3'>"
    do i = 1, n_bdy_faces
      id_face = face_ids(i)
      if( .not. mesh%elem(mesh%face(id_face)%left_neigh)%is_ghost ) then
        write (fn, *) mesh%face(id_face)%coord
      end if
    end do
    write(fn, *) "</DataArray>"

    write(fn, *) "<DataArray type='Float64' Name='Cp' format='ascii' NumberOfComponents='1'>"
    do i = 1, n_bdy_faces
      id_face = face_ids(i)
      if( .not. mesh%elem(mesh%face(id_face)%left_neigh)%is_ghost ) then
        write (fn, *) cp(i)
      end if
    end do
    write(fn, *) "</DataArray>"

    write(fn, *) "<DataArray type='Float64' Name='q' format='ascii' NumberOfComponents='1'>"
    do i = 1, n_bdy_faces
      id_face = face_ids(i)
      if( .not. mesh%elem(mesh%face(id_face)%left_neigh)%is_ghost ) then
        write (fn, *) q(i)/mesh%face(id_face)%area
      end if
    end do
    write(fn, *) "</DataArray>"

    write(fn, *) "<DataArray type='Float64' Name='q_old' format='ascii' NumberOfComponents='1'>"
    do i = 1, n_bdy_faces
      id_face = face_ids(i)
      if( .not. mesh%elem(mesh%face(id_face)%left_neigh)%is_ghost ) then
        write (fn, *) q_old(i)/mesh%face(id_face)%area
      end if
    end do
    write(fn, *) "</DataArray>"

    write(fn, *) "<DataArray type='Float64' Name='tau' format='ascii' NumberOfComponents='3'>"
    do i = 1, n_bdy_faces
      if( .not. mesh%elem(mesh%face(face_ids(i))%left_neigh)%is_ghost ) write (fn, *) tau(:, i)
    end do
    write(fn, *) "</DataArray>"

    write(fn, *) "<DataArray type='Float64' Name='Cf' format='ascii' NumberOfComponents='1'>"
    do i = 1, n_bdy_faces
      if( .not. mesh%elem(mesh%face(face_ids(i))%left_neigh)%is_ghost ) &
        write (fn, *) norm2(tau(:, i))/(0.5_DOUBLE*rhoinf*vinf**2)
    end do
    write(fn, *) "</DataArray>"

    write(fn, *) "<DataArray type='Float64' Name='tau_spc' format='ascii' NumberOfComponents='3'>"
    do i = 1, n_bdy_faces
      if( .not. mesh%elem(mesh%face(face_ids(i))%left_neigh)%is_ghost ) write (fn, *) tau_spc(:, i)
    end do
    write(fn, *) "</DataArray>"

    write(fn, *) "<DataArray type='Float64' Name='Density' format='ascii' NumberOfComponents='1'>"
    do i = 1, n_bdy_faces
      id_face = face_ids(i)
      if( .not. mesh%elem(mesh%face(id_face)%left_neigh)%is_ghost ) then
        id_elem = mesh%face(id_face)%left_neigh
        write (fn, *) sol(1, id_elem)
      end if
    end do
    write(fn, *) "</DataArray>"

    write(fn, *) "<DataArray type='Float64' Name='Temperature' format='ascii' NumberOfComponents='1'>"
    do i = 1, n_bdy_faces
      id_face = face_ids(i)
      if( .not. mesh%elem(mesh%face(id_face)%left_neigh)%is_ghost ) then
        id_elem = mesh%face(id_face)%left_neigh
        write (fn, *) temp_u(sol(:, id_elem))
      end if
    end do
    write(fn, *) "</DataArray>"

    write(fn, *) "<DataArray type='Float64' Name='Pressure' format='ascii' NumberOfComponents='1'>"
    do i = 1, n_bdy_faces
      id_face = face_ids(i)
      if( .not. mesh%elem(mesh%face(id_face)%left_neigh)%is_ghost ) then
        id_elem = mesh%face(id_face)%left_neigh
        w = conserv_to_primit(sol(:, id_elem))
        write (fn, *) w(5)
      end if
    end do
    write(fn, *) "</DataArray>"

    write(fn, *) "<DataArray type='Float64' Name='Theta3' format='ascii' NumberOfComponents='1'>"
    do i = 1, n_bdy_faces
      id_face = face_ids(i)
      if( .not. mesh%elem(mesh%face(id_face)%left_neigh)%is_ghost ) then
        id_elem = mesh%face(id_face)%left_neigh
        write (fn, *) atan2(-mesh%elem(id_elem)%coord(2), -mesh%elem(id_elem)%coord(1))
      end if
    end do
    write(fn, *) "</DataArray>"

    write(fn, *) "</CellData>"

    write(fn, *) "</Piece>"
    write(fn, *) "</UnstructuredGrid>"
    write(fn, *) "</VTKFile>"
    close(fn)
  end subroutine write_coeffs_vtu

  subroutine write_sol_vtu(mesh, filename, sol, delta_sol, grad, vp, h_p, mat_h_p)
    use mpi
    use mesh2d_geometry_module, only: mesh_is_2d
    use, intrinsic :: ieee_arithmetic
    use ns_global_data_module
    use ns_euler_exact_sol_module, only: sol_isentropic_vortex
    use ns_euler_primitives_module, only: conserv_to_primit, sound_speed_w, &
      mach_u, temp_u
    use ns_euler_recon_module, only: compute_nodal_grad
    use ns_euler_zb_module, only: compute_nodal_pressure_LS, compute_nodal_velocity_LS, &
      compute_corr2, compute_corr_ducros, compute_corr_pressure, compute_corr_pressure_div
    use ns_euler_recon_module, only: omega_ducros
    use ns_vectorial_diffusion_module, only: mu_sutherland, mu_keyes
    use linear_solver_module
    use ns_mesh_metric_module, only: compute_hessian
    implicit none

    type(mesh_type), intent(in) :: mesh
    real(kind=DOUBLE), dimension(5, mesh%n_elems), intent(in) :: sol, delta_sol
    real(kind=DOUBLE), dimension(:, :, :), intent(in) :: grad
    real(kind=DOUBLE), dimension(3, mesh%n_vert), intent(inout) :: vp
    real(kind=DOUBLE), dimension(mesh%n_vert), intent(inout) :: h_p
    real(kind=DOUBLE), dimension(3, 3, mesh%n_vert), intent(in) :: mat_h_p

    character(len=*), intent(in) :: filename


    integer(kind=ENTIER) :: me, num_procs, mpi_ierr
    integer(kind=ENTIER) :: n_interior_elems, n_interior_vert
    integer(kind=ENTIER) :: fn, i, j, s, id_face, k
    real(kind=DOUBLE) :: dmin, dmax

    real(kind=DOUBLE) :: pp
    real(kind=DOUBLE), dimension(5) :: w
    real(kind=DOUBLE), dimension(3, 5) :: nodal_grad
    integer(kind=ENTIER), dimension(:), allocatable :: id_vert_no_ghost
    integer(kind=ENTIER), dimension(:), allocatable :: local_id_vert_no_ghost
    real(kind=DOUBLE), dimension(3, 3) :: hessian
    real(kind=DOUBLE), dimension(mesh%n_elems) :: sol_phi

    call MPI_COMM_SIZE(MPI_COMM_WORLD, num_procs, mpi_ierr)
    call MPI_COMM_RANK(MPI_COMM_WORLD, me, mpi_ierr)

    allocate(id_vert_no_ghost(mesh%n_vert))
    id_vert_no_ghost = 0
    n_interior_vert = 0
    do i=1, mesh%n_vert
      if ( .not. mesh%vert(i)%is_ghost ) then
        n_interior_vert = n_interior_vert + 1
        id_vert_no_ghost(i) = n_interior_vert
      end if
    end do

    n_interior_elems = 0
    do i=1, mesh%n_elems
      if ( .not. mesh%elem(i)%is_ghost ) n_interior_elems = n_interior_elems + 1
    end do

    open(newunit=fn, file=trim(adjustl(filename)))

    write(fn, *) "<VTKFile type='UnstructuredGrid' version='1.0' &
      &byte_order='LittleEndian' header_type='UInt64'>"
    write(fn, *) "<UnstructuredGrid>\n<Piece NumberOfPoints='", n_interior_vert, &
      &"' NumberOfCells='", n_interior_elems, "'>"

    dmin = 1e100_DOUBLE
    dmax = -1e100_DOUBLE
    do i=1, mesh%n_vert
      if( .not. mesh%vert(i)%is_ghost ) then
        do j=1, 3
          if( mesh%vert(i)%coord(j) > dmax ) dmax = mesh%vert(i)%coord(j)
          if( mesh%vert(i)%coord(j) < dmin ) dmin = mesh%vert(i)%coord(j)
        end do
      end if
    end do

    write(fn, *) "<Points>"
    write(fn, *) " <DataArray type='Float64' Name='Points' NumberOfComponents='3' &
      & format='ascii' RangeMin='", dmin, "' RangeMax='", dmax, "'>"

    do i=1, mesh%n_vert
      if( .not. mesh%vert(i)%is_ghost ) then
        write(fn, *) mesh%vert(i)%coord(:)
      end if
    end do

    write(fn, *) "</DataArray>"
    write(fn, *) "</Points>"
    write(fn, *) "<Cells>"
    write(fn, *) "<DataArray type='Int64' Name='connectivity' format='ascii' &
      &RangeMin='0' RangeMax='", mesh%n_vert-1, "'>"
    do i=1, mesh%n_elems
      if( .not. mesh%elem(i)%is_ghost ) then
        write(fn, *) id_vert_no_ghost(mesh%elem(i)%vert) - 1
      end if
    end do
    write(fn, *) "</DataArray>"

    s = 0
    do i=1, mesh%n_elems
      if( .not. mesh%elem(i)%is_ghost ) then
        s = s + mesh%elem(i)%n_vert
      end if
    end do

    write(fn, *) "<DataArray type='Int64' Name='offsets' format='ascii' &
      &RangeMin='", 0, "' RangeMax='", s, "'>"

    s = 0
    do i=1, mesh%n_elems
      if( .not. mesh%elem(i)%is_ghost ) then
        s = s + mesh%elem(i)%n_vert
        write(fn, *) s
      end if
    end do

    write(fn, *) "</DataArray>"

    ! native 2D mesh: polygons (7) from the cell vertex loop, no face lists
    if (mesh_is_2d(mesh)) then
      write(fn, *) "<DataArray type='UInt8' Name='types' format='ascii' &
        &RangeMin='7' RangeMax='7'>"
      do i=1, mesh%n_elems
        if( .not. mesh%elem(i)%is_ghost ) write(fn, *) 7
      end do
      write(fn, *) "</DataArray>"
    else
      write(fn, *) "<DataArray type='UInt8' Name='types' format='ascii' &
        &RangeMin='42' RangeMax='42'>"

      do i=1, mesh%n_elems
        if( .not. mesh%elem(i)%is_ghost ) then
          write(fn, *) 42 !Type for polyhedra
        end if
      end do

      write(fn, *) "</DataArray>"
      write(fn, *) "<DataArray type='Int64' Name='faces' format='ascii' &
        &RangeMin='0' RangeMax='", mesh%n_vert-1, "'>"

      do i=1, mesh%n_elems
        if( .not. mesh%elem(i)%is_ghost ) then
          write(fn, *) mesh%elem(i)%n_faces
          do j=1, mesh%elem(i)%n_faces
            id_face = mesh%elem(i)%face(j)
            allocate(local_id_vert_no_ghost(mesh%face(id_face)%n_vert))
            do k=1, mesh%face(id_face)%n_vert
              local_id_vert_no_ghost(k) = id_vert_no_ghost(mesh%face(id_face)%vert(k))
            end do
            !write(fn, *) mesh%face(id_face)%n_vert, mesh%face(id_face)%vert(:) - 1
            write(fn, *) mesh%face(id_face)%n_vert, local_id_vert_no_ghost - 1
            deallocate(local_id_vert_no_ghost)
          end do
        end if
      end do

      write(fn, *) "</DataArray>"

      s = 0
      do i=1, mesh%n_elems
        if( .not. mesh%elem(i)%is_ghost ) then
          do j=1, mesh%elem(i)%n_faces
            id_face = mesh%elem(i)%face(j)
            s = s + mesh%face(id_face)%n_vert + 1
          end do
          s = s + 1
        end if
      end do

      write(fn, *) "<DataArray type='Int64' Name='faceoffsets' format='ascii' &
        &RangeMin='", 0, "' RangeMax='", s, "'>"

      s = 0
      do i=1, mesh%n_elems
        if( .not. mesh%elem(i)%is_ghost ) then
          do j=1, mesh%elem(i)%n_faces
            id_face = mesh%elem(i)%face(j)
            s = s + mesh%face(id_face)%n_vert + 1
          end do
          s = s + 1
          write(fn, *) s
        end if
      end do

      write(fn, *) "</DataArray>"
    end if
    write(fn, *) "</Cells>"

    !Point data
    write(fn, *) "<PointData>"

    write(fn, *) "<DataArray type='Float64' Name='Nodal_Velocity' format='ascii' NumberOfComponents='3'>"
    do i=1, mesh%n_vert
      if( .not. mesh%vert(i)%is_ghost ) then
        call compute_nodal_velocity_LS(mesh, i, sol, grad, vp, h_p, second_order)
        if (.not. all(ieee_is_finite(vp(:, i)))) vp(:, i) = 0.0_DOUBLE
        write (fn, *) vp(:, i)
      end if
    end do
    write(fn, *) "</DataArray>"

    write(fn, *) "<DataArray type='Float64' Name='Nodal_Pressure' format='ascii' NumberOfComponents='1'>"
    do i=1, mesh%n_vert
      if( .not. mesh%vert(i)%is_ghost ) then
        call compute_nodal_pressure_LS(mesh, i, sol, grad, pp, h_p, second_order)
        if (.not. ieee_is_finite(pp)) pp = 0.0_DOUBLE
        write (fn, *) pp
      end if
    end do
    write(fn, *) "</DataArray>"

    write(fn, *) "<DataArray type='Float64' Name='Nodal_Length' format='ascii' NumberOfComponents='3'>"
    do i=1, mesh%n_vert
      if( .not. mesh%vert(i)%is_ghost ) then
        write (fn, *) mat_h_p(1,1,i), mat_h_p(2,2,i), mat_h_p(3,3,i)
      end if
    end do
    write(fn, *) "</DataArray>"

    write(fn, *) "<DataArray type='Float64' Name='Nodal_Grad_Density' format='ascii' NumberOfComponents='3'>"
    do i=1, mesh%n_vert
      if( .not. mesh%vert(i)%is_ghost ) then
        call compute_nodal_grad(mesh, i, sol, nodal_grad)
        write (fn, *) nodal_grad(:, 1)
      end if
    end do
    write(fn, *) "</DataArray>"

    write(fn, *) "<DataArray type='Float64' Name='Nodal_Grad_Velocity_X' format='ascii' NumberOfComponents='3'>"
    do i=1, mesh%n_vert
      if( .not. mesh%vert(i)%is_ghost ) then
        call compute_nodal_grad(mesh, i, sol, nodal_grad)
        write (fn, *) nodal_grad(:, 2)
      end if
    end do
    write(fn, *) "</DataArray>"

    write(fn, *) "<DataArray type='Float64' Name='Nodal_Grad_Velocity_Y' format='ascii' NumberOfComponents='3'>"
    do i=1, mesh%n_vert
      if( .not. mesh%vert(i)%is_ghost ) then
        call compute_nodal_grad(mesh, i, sol, nodal_grad)
        write (fn, *) nodal_grad(:, 3)
      end if
    end do
    write(fn, *) "</DataArray>"

    write(fn, *) "<DataArray type='Float64' Name='Nodal_Grad_Velocity_Z' format='ascii' NumberOfComponents='3'>"
    do i=1, mesh%n_vert
      if( .not. mesh%vert(i)%is_ghost ) then
        call compute_nodal_grad(mesh, i, sol, nodal_grad)
        write (fn, *) nodal_grad(:, 4)
      end if
    end do
    write(fn, *) "</DataArray>"

    write(fn, *) "<DataArray type='Float64' Name='Nodal_Grad_Pressure' format='ascii' NumberOfComponents='3'>"
    do i=1, mesh%n_vert
      if( .not. mesh%vert(i)%is_ghost ) then
        call compute_nodal_grad(mesh, i, sol, nodal_grad)
        write (fn, *) nodal_grad(:, 5)
      end if
    end do
    write(fn, *) "</DataArray>"

    write(fn, *) "<DataArray type='Float64' Name='Hessian Mach' format='ascii' NumberOfComponents='9'>"
    do i=1, mesh%n_elems
      sol_phi(i) = mach_u(sol(:, i))
    end do
    do i=1, mesh%n_vert
      if( .not. mesh%vert(i)%is_ghost ) then
        call compute_hessian(mesh, i, sol_phi, hessian)
        write (fn, *) hessian
      end if
    end do
    write(fn, *) "</DataArray>"

    write(fn, *) "<DataArray type='Float64' Name='Hessian Temp' format='ascii' NumberOfComponents='9'>"
    do i=1, mesh%n_elems
      sol_phi(i) = temp_u(sol(:, i))
    end do
    do i=1, mesh%n_vert
      if( .not. mesh%vert(i)%is_ghost ) then
        call compute_hessian(mesh, i, sol_phi, hessian)
        write (fn, *) hessian
      end if
    end do
    write(fn, *) "</DataArray>"

    write(fn, *) "<DataArray type='Float64' Name='Corr2' format='ascii' NumberOfComponents='1'>"
    do i=1, mesh%n_vert
      if( .not. mesh%vert(i)%is_ghost ) then
        call compute_corr2(mesh, i, sol, grad, pp, second_order)
        write (fn, *) pp
      end if
    end do
    write(fn, *) "</DataArray>"

    write(fn, *) "<DataArray type='Float64' Name='Corr_Ducros' format='ascii' NumberOfComponents='1'>"
    do i=1, mesh%n_vert
      if( .not. mesh%vert(i)%is_ghost ) then
        call compute_corr_ducros(mesh, i, sol, grad, pp, second_order)
        write (fn, *) pp
      end if
    end do
    write(fn, *) "</DataArray>"

    write(fn, *) "<DataArray type='Float64' Name='Corr_Pressure' format='ascii' NumberOfComponents='1'>"
    do i=1, mesh%n_vert
      if( .not. mesh%vert(i)%is_ghost ) then
        call compute_corr_pressure(mesh, i, sol, grad, pp, second_order)
        write (fn, *) pp
      end if
    end do
    write(fn, *) "</DataArray>"

    write(fn, *) "<DataArray type='Float64' Name='Corr_Pressure_Div' format='ascii' NumberOfComponents='1'>"
    do i=1, mesh%n_vert
      if( .not. mesh%vert(i)%is_ghost ) then
        call compute_corr_pressure_div(mesh, i, sol, grad, pp, second_order)
        write (fn, *) pp
      end if
    end do
    write(fn, *) "</DataArray>"

    write(fn, *) "</PointData>"

    !Cell data
    write(fn, *) "<CellData>"

    write(fn, *) "<DataArray type='Float64' Name='Centroid' format='ascii' NumberOfComponents='3'>"
    do i=1, mesh%n_elems
      if( .not. mesh%elem(i)%is_ghost ) then
        write(fn, *) mesh%elem(i)%coord
      end if
    end do
    write(fn, *) "</DataArray>"

    write(fn, *) "<DataArray type='Int32' Name='Tag' format='ascii' NumberOfComponents='1'>"
    do i=1, mesh%n_elems
      if( .not. mesh%elem(i)%is_ghost ) then
        write (fn, *) mesh%elem(i)%tag
      end if
    end do
    write(fn, *) "</DataArray>"

    write(fn, *) "<DataArray type='Int32' Name='MPI_Color' format='ascii' NumberOfComponents='1'>"
    do i=1, mesh%n_elems
      if( .not. mesh%elem(i)%is_ghost ) then
        write(fn, *) me
      end if
    end do
    write(fn, *) "</DataArray>"

    write(fn, *) "<DataArray type='Float64' Name='Density' format='ascii' NumberOfComponents='1'>"
    do i=1, mesh%n_elems
      if( .not. mesh%elem(i)%is_ghost ) then
        write(fn, *) sol(1, i)
      end if
    end do
    write(fn, *) "</DataArray>"

    write(fn, *) "<DataArray type='Float64' Name='Momentum' format='ascii' NumberOfComponents='3'>"
    do i=1, mesh%n_elems
      if( .not. mesh%elem(i)%is_ghost ) then
        write(fn, *) sol(2:4, i)
      end if
    end do
    write(fn, *) "</DataArray>"

    write(fn, *) "<DataArray type='Float64' Name='Energy' format='ascii' NumberOfComponents='1'>"
    do i=1, mesh%n_elems
      if( .not. mesh%elem(i)%is_ghost ) then
        write(fn, *) sol(5, i)/sol(1, i)
      end if
    end do
    write(fn, *) "</DataArray>"

    write(fn, *) "<DataArray type='Float64' Name='Velocity' format='ascii' NumberOfComponents='3'>"
    do i=1, mesh%n_elems
      if( .not. mesh%elem(i)%is_ghost ) then
        write(fn, *) sol(2:4, i)/sol(1, i)
      end if
    end do
    write(fn, *) "</DataArray>"

    write(fn, *) "<DataArray type='Float64' Name='Pressure' format='ascii' NumberOfComponents='1'>"
    do i=1, mesh%n_elems
      if( .not. mesh%elem(i)%is_ghost ) then
        w = conserv_to_primit(sol(:, i))
        write(fn, *) w(5)
      end if
    end do
    write(fn, *) "</DataArray>"

    write(fn, *) "<DataArray type='Float64' Name='Internal_energy' format='ascii' NumberOfComponents='1'>"
    do i=1, mesh%n_elems
      if( .not. mesh%elem(i)%is_ghost ) then
        write (fn, *) sol(5, i)/sol(1, i) - 0.5_DOUBLE*norm2(sol(2:4, i)/sol(1, i))**2
      end if
    end do
    write(fn, *) "</DataArray>"

    write(fn, *) "<DataArray type='Float64' Name='H' format='ascii' NumberOfComponents='1'>"
    do i=1, mesh%n_elems
      if( .not. mesh%elem(i)%is_ghost ) then
        w = conserv_to_primit(sol(:, i))
        write (fn, *) sol(5, i)/sol(1, i) + w(5)/sol(1, i)
      end if
    end do
    write(fn, *) "</DataArray>"

    write(fn, *) "<DataArray type='Float64' Name='Mach' format='ascii' NumberOfComponents='1'>"
    do i=1, mesh%n_elems
      if( .not. mesh%elem(i)%is_ghost ) then
        w = conserv_to_primit(sol(:, i))
        write (fn, *) norm2(sol(2:4, i)/sol(1, i))/sound_speed_w(w)
      end if
    end do
    write(fn, *) "</DataArray>"

    write(fn, *) "<DataArray type='Float64' Name='Temperature' format='ascii' NumberOfComponents='1'>"
    do i=1, mesh%n_elems
      if( .not. mesh%elem(i)%is_ghost ) then
        write (fn, *) temp_u(sol(:, i))
      end if
    end do
    write(fn, *) "</DataArray>"

    write(fn, *) "<DataArray type='Float64' Name='mu' format='ascii' NumberOfComponents='1'>"
    do i=1, mesh%n_elems
      if( .not. mesh%elem(i)%is_ghost ) then
        if( use_keyes ) then
          write (fn, *) mu_keyes(sol(:, i))
        else if( use_sutherland ) then
          write (fn, *) mu_sutherland(sol(:, i))
        else
          write (fn, *) mu_p
        end if
      end if
    end do
    write(fn, *) "</DataArray>"

    write(fn, *) "<DataArray type='Float64' Name='Ducros' format='ascii' NumberOfComponents='1'>"
    do i=1, mesh%n_elems
      if( .not. mesh%elem(i)%is_ghost ) then
        write (fn, *) omega_ducros(mesh, sol, i)
      end if
    end do
    write(fn, *) "</DataArray>"

    write(fn, *) "<DataArray type='Float64' Name='r' format='ascii' NumberOfComponents='1'>"
    do i=1, mesh%n_elems
      if( .not. mesh%elem(i)%is_ghost ) then
        write (fn, *) norm2(mesh%elem(i)%coord)
      end if
    end do
    write(fn, *) "</DataArray>"

    write(fn, *) "<DataArray type='Float64' Name='rxy' format='ascii' NumberOfComponents='1'>"
    do i=1, mesh%n_elems
      if( .not. mesh%elem(i)%is_ghost ) then
        write (fn, *) norm2(mesh%elem(i)%coord(1:2))
      end if
    end do
    write(fn, *) "</DataArray>"

    write(fn, *) "<DataArray type='Float64' Name='Theta3' format='ascii' NumberOfComponents='1'>"
    do i=1, mesh%n_elems
      if( .not. mesh%elem(i)%is_ghost ) then
        write (fn, *) atan2(-mesh%elem(i)%coord(2), -mesh%elem(i)%coord(1))
      end if
    end do
    write(fn, *) "</DataArray>"

    if( second_order ) then
      write(fn, *) "<DataArray type='Float64' Name='Density_Grad' format='ascii' NumberOfComponents='3'>"
      do i=1, mesh%n_elems
        if( .not. mesh%elem(i)%is_ghost ) then
          write (fn, *) grad(:, 1, i)
        end if
      end do
      write(fn, *) "</DataArray>"

      write(fn, *) "<DataArray type='Float64' Name='Velocity_X_Grad' format='ascii' NumberOfComponents='3'>"
      do i=1, mesh%n_elems
        if( .not. mesh%elem(i)%is_ghost ) then
          write (fn, *) grad(:, 2, i)
        end if
      end do
      write(fn, *) "</DataArray>"

      write(fn, *) "<DataArray type='Float64' Name='Velocity_Y_Grad' format='ascii' NumberOfComponents='3'>"
      do i=1, mesh%n_elems
        if( .not. mesh%elem(i)%is_ghost ) then
          write (fn, *) grad(:, 3, i)
        end if
      end do
      write(fn, *) "</DataArray>"

      write(fn, *) "<DataArray type='Float64' Name='Velocity_Z_Grad' format='ascii' NumberOfComponents='3'>"
      do i=1, mesh%n_elems
        if( .not. mesh%elem(i)%is_ghost ) then
          write (fn, *) grad(:, 4, i)
        end if
      end do
      write(fn, *) "</DataArray>"

      write(fn, *) "<DataArray type='Float64' Name='Pressure_Grad' format='ascii' NumberOfComponents='3'>"
      do i=1, mesh%n_elems
        if( .not. mesh%elem(i)%is_ghost ) then
          write (fn, *) grad(:, 5, i)
        end if
      end do
      write(fn, *) "</DataArray>"
    end if

    write(fn, *) "<DataArray type='Float64' Name='Residual' format='ascii' NumberOfComponents='1'>"
    do i=1, mesh%n_elems
      if( .not. mesh%elem(i)%is_ghost ) then
        write (fn, *) norm2(delta_sol(:, i))
      end if
    end do
    write(fn, *) "</DataArray>"

    write(fn, *) "</CellData>"

    write(fn, *) "</Piece>"
    write(fn, *) "</UnstructuredGrid>"
    write(fn, *) "</VTKFile>"

    close(fn)
  end subroutine write_sol_vtu

  subroutine write_sol_meta_pvtu(filename, iaff_char)
    use mpi
    use mpi_module
    use ns_global_data_module, only: second_order, scheme
    implicit none

    character(len=*), intent(in) :: filename, iaff_char

    integer(kind=ENTIER) :: fn, i, num_procs, me, mpi_ierr
    character(len=255) :: i_char

    call MPI_COMM_SIZE(MPI_COMM_WORLD, num_procs, mpi_ierr)
    call MPI_COMM_RANK(MPI_COMM_WORLD, me, mpi_ierr)

    if( me == 0 ) then
      open(newunit=fn, file=trim(adjustl(filename)))

      write(fn, *) "<VTKFile type='PUnstructuredGrid' version='0.1' byte_order='LittleEndian' header_type='UInt64'>"
      write(fn, *) "<PUnstructuredGrid GhostLevel='0'>"
      write(fn, *) "<PPoints>"
      write(fn, *) "<PDataArray type='Float64' Name='Points' NumberOfComponents='3'/>"
      write(fn, *) "</PPoints>"
      write(fn, *) "<PCells>"
      write(fn, *) "<PDataArray type='Int64' Name='connectivity' NumberOfComponents='1'/>"
      write(fn, *) "<PDataArray type='Int64' Name='offsets'      NumberOfComponents='1'/>"
      write(fn, *) "<PDataArray type='UInt8' Name='types'        NumberOfComponents='1'/>"
      write(fn, *) "</PCells>"
      write(fn, *) "<PPointData>"
      write(fn, *) "<PDataArray type='Float64' Name='Nodal_Velocity' format='ascii' NumberOfComponents='3'/>"
      write(fn, *) "<PDataArray type='Float64' Name='Nodal_Pressure' format='ascii' NumberOfComponents='1'/>"
      write(fn, *) "<PDataArray type='Float64' Name='Nodal_Length' format='ascii' NumberOfComponents='3'/>"
      write(fn, *) "<PDataArray type='Float64' Name='Nodal_Grad_Density' NumberOfComponents='3'/>"
      write(fn, *) "<PDataArray type='Float64' Name='Nodal_Grad_Velocity_X' NumberOfComponents='3'/>"
      write(fn, *) "<PDataArray type='Float64' Name='Nodal_Grad_Velocity_Y' NumberOfComponents='3'/>"
      write(fn, *) "<PDataArray type='Float64' Name='Nodal_Grad_Velocity_Z' NumberOfComponents='3'/>"
      write(fn, *) "<PDataArray type='Float64' Name='Nodal_Grad_Pressure' NumberOfComponents='3'/>"
      write(fn, *) "<PDataArray type='Float64' Name='Hessian Mach' NumberOfComponents='9'/>"
      write(fn, *) "<PDataArray type='Float64' Name='Hessian Temp' NumberOfComponents='9'/>"
      write(fn, *) "<PDataArray type='Float64' Name='Corr2' format='ascii' NumberOfComponents='1'/>"
      write(fn, *) "<PDataArray type='Float64' Name='Corr_Ducros' format='ascii' NumberOfComponents='1'/>"
      write(fn, *) "<PDataArray type='Float64' Name='Corr_Pressure' format='ascii' NumberOfComponents='1'/>"
      write(fn, *) "<PDataArray type='Float64' Name='Corr_Pressure_Div' format='ascii' NumberOfComponents='1'/>"
      write(fn, *) "</PPointData>"
      write(fn, *) "<PCellData>"
      write(fn, *) "<PDataArray type='Float64' Name='Centroid' NumberOfComponents='3'/>"
      write(fn, *) "<PDataArray type='Int32' Name='Tag' NumberOfComponents='1'/>"
      write(fn, *) "<PDataArray type='Int32' Name='MPI_Color' NumberOfComponents='1'/>"
      write(fn, *) "<PDataArray type='Float64' Name='Density' NumberOfComponents='1'/>"
      write(fn, *) "<PDataArray type='Float64' Name='Momentum' NumberOfComponents='3'/>"
      write(fn, *) "<PDataArray type='Float64' Name='Energy' NumberOfComponents='1'/>"
      write(fn, *) "<PDataArray type='Float64' Name='Velocity' NumberOfComponents='3'/>"
      write(fn, *) "<PDataArray type='Float64' Name='Pressure' NumberOfComponents='1'/>"
      write(fn, *) "<PDataArray type='Float64' Name='Internal_energy' NumberOfComponents='1'/>"
      write(fn, *) "<PDataArray type='Float64' Name='H' NumberOfComponents='1'/>"
      write(fn, *) "<PDataArray type='Float64' Name='Mach' NumberOfComponents='1'/>"
      write(fn, *) "<PDataArray type='Float64' Name='Temperature' NumberOfComponents='1'/>"
      write(fn, *) "<PDataArray type='Float64' Name='mu' NumberOfComponents='1'/>"
      write(fn, *) "<PDataArray type='Float64' Name='Ducros' NumberOfComponents='1'/>"
      write(fn, *) "<PDataArray type='Float64' Name='r' NumberOfComponents='1'/>"
      write(fn, *) "<PDataArray type='Float64' Name='rxy' NumberOfComponents='1'/>"
      write(fn, *) "<PDataArray type='Float64' Name='Theta3' NumberOfComponents='1'/>"
      if( second_order ) then
        write(fn, *) "<PDataArray type='Float64' Name='Density_Grad' NumberOfComponents='3'/>"
        write(fn, *) "<PDataArray type='Float64' Name='Velocity_X_Grad' NumberOfComponents='3'/>"
        write(fn, *) "<PDataArray type='Float64' Name='Velocity_Y_Grad' NumberOfComponents='3'/>"
        write(fn, *) "<PDataArray type='Float64' Name='Velocity_Z_Grad' NumberOfComponents='3'/>"
        write(fn, *) "<PDataArray type='Float64' Name='Pressure_Grad' NumberOfComponents='3'/>"
      end if
      write(fn, *) "<PDataArray type='Float64' Name='Residual' NumberOfComponents='1'/>"
      write(fn, *) "</PCellData>"

      do i=0, num_procs-1
        write(i_char, *) i
        write(fn, *) "<Piece Source='"//trim(adjustl(i_char))//"_output_"//&
          trim(adjustl(iaff_char))//".vtu'/>"
      end do

      write(fn, *) "</PUnstructuredGrid>"
      write(fn, *) "</VTKFile>"

      close(fn)
    end if

    call mpi_barrier(mpi_comm_world, mpi_ierr)
  end subroutine write_sol_meta_pvtu

  subroutine write_sol_meta_pvtu_coeffs(filename, iaff_char)
    use mpi
    use mpi_module
    use ns_global_data_module, only: second_order
    implicit none

    character(len=*), intent(in) :: filename, iaff_char

    integer(kind=ENTIER) :: fn, i, num_procs, me, mpi_ierr
    character(len=255) :: i_char

    call MPI_COMM_SIZE(MPI_COMM_WORLD, num_procs, mpi_ierr)
    call MPI_COMM_RANK(MPI_COMM_WORLD, me, mpi_ierr)

    if( me == 0 ) then
      open(newunit=fn, file=trim(adjustl(filename)))

      write(fn, *) "<VTKFile type='PUnstructuredGrid' version='0.1' byte_order='LittleEndian' header_type='UInt64'>"
      write(fn, *) "<PUnstructuredGrid GhostLevel='0'>"
      write(fn, *) "<PPoints>"
      write(fn, *) "<PDataArray type='Float64' Name='Points' NumberOfComponents='3'/>"
      write(fn, *) "</PPoints>"
      write(fn, *) "<PCells>"
      write(fn, *) "<PDataArray type='Int64' Name='connectivity' NumberOfComponents='1'/>"
      write(fn, *) "<PDataArray type='Int64' Name='offsets'      NumberOfComponents='1'/>"
      write(fn, *) "<PDataArray type='UInt8' Name='types'        NumberOfComponents='1'/>"
      write(fn, *) "</PCells>"
      write(fn, *) "<PCellData>"
      write(fn, *) "<PDataArray type='Float64' Name='Centroid' NumberOfComponents='3'/>"
      write(fn, *) "<PDataArray type='Float64' Name='Density' NumberOfComponents='1'/>"
      write(fn, *) "<PDataArray type='Float64' Name='Pressure' NumberOfComponents='1'/>"
      write(fn, *) "<PDataArray type='Float64' Name='Temperature' NumberOfComponents='1'/>"
      write(fn, *) "<PDataArray type='Float64' Name='Theta3' NumberOfComponents='1'/>"
      write(fn, *) "<PDataArray type='Float64' Name='Cp' NumberOfComponents='1'/>"
      write(fn, *) "<PDataArray type='Float64' Name='q' NumberOfComponents='1'/>"
      write(fn, *) "<PDataArray type='Float64' Name='q_old' NumberOfComponents='1'/>"
      write(fn, *) "<PDataArray type='Float64' Name='tau' NumberOfComponents='3'/>"
      write(fn, *) "<PDataArray type='Float64' Name='Cf' NumberOfComponents='1'/>"
      write(fn, *) "<PDataArray type='Float64' Name='tau_spc' NumberOfComponents='3'/>"
      write(fn, *) "</PCellData>"

      do i=0, num_procs-1
        write(i_char, *) i
        write(fn, *) "<Piece Source='"//trim(adjustl(i_char))//"_coeffs_"//&
          trim(adjustl(iaff_char))//".vtu'/>"
      end do

      write(fn, *) "</PUnstructuredGrid>"
      write(fn, *) "</VTKFile>"

      close(fn)
    end if

    call mpi_barrier(mpi_comm_world, mpi_ierr)
  end subroutine write_sol_meta_pvtu_coeffs

  subroutine write_cell_size_dat(filename, mesh, sol, grad)
    use mpi
    use mpi_module
    use linear_solver_module, only: spectral_decomposition
    use ns_mesh_metric_module, only: compute_cell_metric
    implicit none

    character(len=*), intent(in) :: filename

    type(mesh_type), intent(in) :: mesh
    real(kind=DOUBLE), dimension(5, mesh%n_elems), intent(in) :: sol
    real(kind=DOUBLE), dimension(3, 5, mesh%n_elems), intent(inout) :: grad
    integer(kind=ENTIER) :: fn, i, num_procs, me, mpi_ierr, p, n_cells

    real(kind=DOUBLE), dimension(mesh%n_vert) :: cell_size
    real(kind=DOUBLE), dimension(3, 3, mesh%n_vert) :: cell_metric

    real(kind=DOUBLE), dimension(3, 3) :: Q
    real(kind=DOUBLE), dimension(3) :: Lambda


    call MPI_COMM_SIZE(MPI_COMM_WORLD, num_procs, mpi_ierr)
    call MPI_COMM_RANK(MPI_COMM_WORLD, me, mpi_ierr)

    call compute_cell_metric(mesh, sol, cell_metric)
    do i=1, mesh%n_vert
      call spectral_decomposition(cell_metric(:, :, i),Q,Lambda)
      !cell_size(i) = max(2e-2, sqrt(1.0_DOUBLE/(1e-12+2*maxval(Lambda))))!Mach
      cell_size(i) = max(2e-2, 4e2*sqrt(1.0_DOUBLE/(1e-16+maxval(Lambda))))!Temp
      if( cell_size(i) > 1.0_DOUBLE ) cell_size(i) = -1
    end do

    do p=0, num_procs-1

      n_cells = 0
      do i=1, mesh%n_vert
        if( cell_size(i) > 0.0_DOUBLE) then
          n_cells = n_cells + 1
        end if
      end do
      call MPI_ALLREDUCE(MPI_IN_PLACE, n_cells, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD, mpi_ierr)

      if( me == p ) then
        if( p==0 ) then
          open(newunit=fn, file=trim(adjustl(filename)))
          write(fn, *) n_cells
        else
          open(newunit=fn, file=trim(adjustl(filename)), position='append', status='old')
        end if

        n_cells = 0
        do i=1, mesh%n_vert
          if( cell_size(i) > 0.0_DOUBLE) then
            n_cells = n_cells + 1
          end if
        end do

        do i=1, mesh%n_vert
          if( cell_size(i) > 0.0_DOUBLE) then
            write(fn, *) mesh%vert(i)%coord, cell_size(i)
          end if
        end do

        if( p==num_procs-1 ) write(fn, *) 0
        close(fn)
      end if
      call mpi_barrier(mpi_comm_world, mpi_ierr)
    end do
  end subroutine write_cell_size_dat

  subroutine write_cell_size_mmg(filename, mesh, sol, grad, all_nodal_grad)
    use mpi
    use mpi_module
    use ns_global_data_module, only: second_order
    use ns_euler_recon_module, only: compute_cell_grad_from_nodal_grad
    use sort_module, only: qsort_mat
    use linear_solver_module, only: spectral_decomposition
    use ns_mesh_metric_module, only: compute_cell_metric
    implicit none

    character(len=*), intent(in) :: filename

    type(mesh_type), intent(in) :: mesh
    real(kind=DOUBLE), dimension(5, mesh%n_elems), intent(in) :: sol 
    real(kind=DOUBLE), dimension(3, 5, mesh%n_elems), intent(inout) :: grad
    real(kind=DOUBLE), dimension(3, 5, mesh%n_vert), intent(inout) :: all_nodal_grad
    integer(kind=ENTIER) :: fn, i, num_procs, me, mpi_ierr, n_uniq
    integer(kind=ENTIER) :: j, last_glob, iloc

    integer(kind=ENTIER), dimension(:), allocatable :: n_vert_vect
    real(kind=DOUBLE), dimension(mesh%n_vert) :: cell_size
    real(kind=DOUBLE), dimension(3, 3, mesh%n_vert) :: cell_metric
    integer(kind=ENTIER), dimension(mesh%n_vert) :: id_glob

    integer, dimension(:, :), allocatable :: status

    real(kind=DOUBLE), dimension(:), allocatable :: all_cell_size
    real(kind=DOUBLE), dimension(:,:,:), allocatable :: all_cell_metric
    integer(kind=ENTIER), dimension(:), allocatable :: all_id_glob

    type neigh_type
      real(kind=DOUBLE), dimension(:), allocatable :: cell_size
      real(kind=DOUBLE), dimension(:,:,:), allocatable :: cell_metric
      integer(kind=ENTIER), dimension(:), allocatable :: id_glob
    end type neigh_type

    type(neigh_type), dimension(:), allocatable :: neigh

    real(kind=DOUBLE), dimension(3, 3) :: Q
    real(kind=DOUBLE), dimension(3) :: Lambda

    call MPI_COMM_SIZE(MPI_COMM_WORLD, num_procs, mpi_ierr)
    call MPI_COMM_RANK(MPI_COMM_WORLD, me, mpi_ierr)

    call compute_cell_grad_from_nodal_grad(mesh, sol, grad, all_nodal_grad, 2)
    call compute_cell_metric(mesh, sol, cell_metric)

    do i=1, mesh%n_vert
      call spectral_decomposition(cell_metric(:, :, i),Q,Lambda)
      cell_size(i) = maxval(Lambda)
    end do

    do i=1, mesh%n_vert
      id_glob(i) = mesh%vert(i)%id_glob
    end do

    if( num_procs > 1 ) then
      allocate(n_vert_vect(num_procs))
      n_vert_vect = 0
      call MPI_Gather(mesh%n_vert, 1, MPI_INT, &
        n_vert_vect, 1, MPI_INT, &
        0, MPI_COMM_WORLD, mpi_ierr)

      if( me == 0 ) then
        allocate(status(MPI_STATUS_SIZE, num_procs))
        allocate(neigh(num_procs))
        do i=1, num_procs
          allocate(neigh(i)%cell_size(n_vert_vect(i)))
          allocate(neigh(i)%cell_metric(3, 3, n_vert_vect(i)))
          allocate(neigh(i)%id_glob(n_vert_vect(i)))
        end do
        do i=1, mesh%n_vert
          neigh(1)%cell_size(i) = cell_size(i)
          neigh(1)%cell_metric(:,:,i) = cell_metric(:,:,i)
          neigh(1)%id_glob(i) = mesh%vert(i)%id_glob
        end do
        do i=2, num_procs
          call MPI_RECV(neigh(i)%cell_size, n_vert_vect(i), MPI_DOUBLE, &
            i-1, i-1, MPI_COMM_WORLD, status(:, i), mpi_ierr)
          call MPI_RECV(neigh(i)%cell_metric(1, 1, 1), 3*3*n_vert_vect(i), MPI_DOUBLE, &
            i-1, i-1, MPI_COMM_WORLD, status(:, i), mpi_ierr)
          call MPI_RECV(neigh(i)%id_glob, n_vert_vect(i), MPI_INT, &
            i-1, i-1, MPI_COMM_WORLD, status(:, i), mpi_ierr)
        end do
      else
        call MPI_SEND(cell_size, mesh%n_vert, MPI_DOUBLE, &
          0, me, MPI_COMM_WORLD, mpi_ierr)
        call MPI_SEND(cell_metric, 3*3*mesh%n_vert, MPI_DOUBLE, &
          0, me, MPI_COMM_WORLD, mpi_ierr)
        call MPI_SEND(id_glob, mesh%n_vert, MPI_INT, &
          0, me, MPI_COMM_WORLD, mpi_ierr)
      end if

      call mpi_barrier(mpi_comm_world, mpi_ierr)

      if( me == 0 ) then
        allocate( all_cell_size(sum(n_vert_vect)) )
        allocate( all_cell_metric(3,3,sum(n_vert_vect)) )
        allocate( all_id_glob(sum(n_vert_vect)) )
        iloc = 1
        do i=1, num_procs
          do j=1, n_vert_vect(i)
            all_cell_size(iloc) = neigh(i)%cell_size(j)
            all_cell_metric(:,:,iloc) = neigh(i)%cell_metric(:,:,j)
            all_id_glob(iloc) = neigh(i)%id_glob(j)
            iloc = iloc + 1
          end do
        end do

        !call hpsort_real(sum(n_vert_vect), all_id_glob, all_cell_size)
        call qsort_mat(sum(n_vert_vect), all_id_glob, all_cell_metric)

        n_uniq = 1
        last_glob = all_id_glob(1)
        do i=2, sum(n_vert_vect)
          if(all_id_glob(i) /= last_glob) then
            last_glob = all_id_glob(i)
            n_uniq = n_uniq + 1
          end if
        end do

        open(newunit=fn, file=trim(adjustl(filename)))
        write(fn, *) "MeshVersionFormatted 2"
        write(fn, *) ""
        write(fn, *) "Dimension 3"
        write(fn, *) ""
        write(fn, *) "SolAtVertices"
        write(fn, *) ""
        write(fn, *) n_uniq
        write(fn, *) "1 6"
        write(fn, *) ""

        n_uniq = 1
        last_glob = all_id_glob(1)
        write(fn, *) all_cell_metric(1, 1, 1), &
          all_cell_metric(1, 2, 1), &
          all_cell_metric(1, 3, 1), &
          all_cell_metric(2, 2, 1), &
          all_cell_metric(2, 3, 1), &
          all_cell_metric(3, 3, 1)
        do i=2, sum(n_vert_vect)
          if(all_id_glob(i) /= last_glob) then
            last_glob = all_id_glob(i)
            n_uniq = n_uniq + 1
            write(fn, *) all_cell_metric(1, 1, i), &
              all_cell_metric(1, 2, i), &
              all_cell_metric(1, 3, i), &
              all_cell_metric(2, 2, i), &
              all_cell_metric(2, 3, i), &
              all_cell_metric(3, 3, i)
          end if
        end do

        close(fn)
      end if

      call mpi_barrier(mpi_comm_world, mpi_ierr)
    else 

      !call hpsort_real(mesh%n_vert, id_glob, cell_size)
      call qsort_mat(mesh%n_vert, id_glob, cell_metric)

      open(newunit=fn, file=trim(adjustl(filename)))
      write(fn, *) "MeshVersionFormatted 2"
      write(fn, *) ""
      write(fn, *) "Dimension 3"
      write(fn, *) ""
      write(fn, *) "SolAtVertices"
      write(fn, *) ""
      write(fn, *) mesh%n_vert
      write(fn, *) "1 6"
      write(fn, *) ""

      do i=1, mesh%n_vert
        write(fn, *) cell_metric(1, 1, i), &
          cell_metric(1, 2, i), &
          cell_metric(1, 3, i), &
          cell_metric(2, 2, i), &
          cell_metric(2, 3, i), &
          cell_metric(3, 3, i)
      end do
      close(fn)
    end if

    call mpi_barrier(mpi_comm_world, mpi_ierr)
  end subroutine write_cell_size_mmg

  subroutine init_residual_file(me, fn_residual, mesh)
    use mpi
    use ns_global_data_module, only: write_residual, init_restart, &
      restart_iter, restart_time, restart_cpu_time
    implicit none
    integer(kind=ENTIER), intent(in) :: me
    integer(kind=ENTIER), intent(out) :: fn_residual
    type(mesh_type), intent(in) :: mesh
    integer(kind=ENTIER) :: fn_residual_error, i, mpi_ierr
    character(len=255) :: dummy_read
    real(kind=DOUBLE), dimension(10) :: first_line
    logical :: res_exists
    res_ncells = 0.0_DOUBLE
    do i = 1, mesh%n_elems
      if (.not. mesh%elem(i)%is_ghost) res_ncells = res_ncells + 1.0_DOUBLE
    end do
    call MPI_ALLREDUCE(MPI_IN_PLACE, res_ncells, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD, mpi_ierr)
    if (.not. (write_residual .and. me == 0)) return
    inquire(file="residual.dat", exist=res_exists)
    open(newunit=fn_residual, file="residual.dat")
    if (init_restart .and. res_exists) then
      ! keep the reference of the original run (absent from 8-column files)
      read(fn_residual, *, iostat=fn_residual_error) first_line
      if (fn_residual_error == 0) res_rho0 = first_line(9)
      rewind(fn_residual)
      do
        read(fn_residual, *, iostat=fn_residual_error) &
          restart_iter, restart_time, dummy_read(1:3), restart_cpu_time
        if (fn_residual_error == iostat_end) exit
      end do
      close(fn_residual)
      open(newunit=fn_residual, file="residual.dat", position="append")
    end if
  end subroutine init_residual_file

  subroutine write_iter_info(iter, res, res_vect, me, fn_residual, start_count, count_rate, &
      mesh, sol, delta_sol, cell_grad, nodal_grad, vp, h_p, mat_h_p)
    use ns_global_data_module, only: n_iter_print, local_time_step, t, &
      write_residual, n_iter_residual, restart_iter, &
      restart_cpu_time, n_iter_write_sol, compute_coeffs, activate_diffusion
    implicit none
    integer(kind=ENTIER), intent(in) :: iter, me, fn_residual, start_count, count_rate
    real(kind=DOUBLE), intent(in) :: res
    real(kind=DOUBLE), dimension(5), intent(in) :: res_vect
    type(mesh_type), intent(in) :: mesh
    real(kind=DOUBLE), dimension(5, mesh%n_elems), intent(in) :: sol, delta_sol
    real(kind=DOUBLE), dimension(3, 5, mesh%n_elems), intent(inout) :: cell_grad
    real(kind=DOUBLE), dimension(3, 5, mesh%n_vert), intent(inout) :: nodal_grad
    real(kind=DOUBLE), dimension(3, mesh%n_vert), intent(inout) :: vp
    real(kind=DOUBLE), dimension(mesh%n_vert), intent(inout) :: h_p
    real(kind=DOUBLE), dimension(3, 3, mesh%n_vert), intent(in) :: mat_h_p
    integer(kind=ENTIER) :: end_count
    real(kind=DOUBLE) :: rcp, rq
    ! cols 11-12: wall residual (Cp, q) per iteration, zero without compute_coeffs (q: zero in Euler)
    rcp = 0.0_DOUBLE; rq = 0.0_DOUBLE
    if (write_residual .and. compute_coeffs .and. mod(iter, n_iter_residual) == 0) &
      call wall_residual(mesh, sol, activate_diffusion, n_iter_residual, rcp, rq)
    if (me == 0 .and. mod(iter, n_iter_print) == 0) then
      if (local_time_step) then
        print *, iter, res
      else
        print *, iter, t
      end if
    end if
    if (me == 0 .and. write_residual .and. mod(iter, n_iter_residual) == 0) then
      call system_clock(end_count)
      if (res_rho0 < 0.0_DOUBLE) res_rho0 = max(res_vect(1)/sqrt(res_ncells), tiny(1.0_DOUBLE))
      write(fn_residual, *) iter + restart_iter, &
        restart_cpu_time + real(end_count-start_count, DOUBLE)/real(count_rate, DOUBLE), res, res_vect, &
        res_vect(1)/sqrt(res_ncells), res_vect(1)/sqrt(res_ncells)/res_rho0, rcp, rq
    end if
    if (n_iter_write_sol > 0) then
      if (mod(iter+1, n_iter_write_sol) == 0) &
        call write_sol(mesh, sol, delta_sol, cell_grad, vp, h_p, mat_h_p, me, (iter+1)/n_iter_write_sol)
    end if
  end subroutine write_iter_info

  subroutine restart_from_vtu_file(mesh, sol, restart_file, me, num_procs)
    implicit none

    type(mesh_type), intent(in) :: mesh
    real(kind=DOUBLE), dimension(5, mesh%n_elems), intent(inout) :: sol
    integer(kind=ENTIER), intent(in) :: me, num_procs
    character(len=*), intent(in) :: restart_file

    integer(kind=ENTIER) :: i, vtkin
    character(len=255) :: text, me_str, mpi_restart_file

    if (num_procs > 1) then
      write (me_str, *) me
      mpi_restart_file = trim(adjustl(me_str))//"_"//trim(adjustl(restart_file))
      open (newunit=vtkin, file=trim(mpi_restart_file), status="old")
    else
      open (newunit=vtkin, file=trim(restart_file), status="old")
    end if

    read (vtkin, '(a)') text
    do while (" <DataArray type='Float64' Name='Density' format='ascii' NumberOfComponents='1'>" /= text(:80))
      read (vtkin, '(a)') text
    end do
    do i = 1, mesh%n_elems
      if (.not. mesh%elem(i)%is_ghost) then
        read (vtkin, *) sol(1, i)
      end if
    end do

    do while (" <DataArray type='Float64' Name='Momentum' format='ascii' NumberOfComponents='3'>" /= text(:81))
      read (vtkin, '(a)') text
    end do
    do i = 1, mesh%n_elems
      if (.not. mesh%elem(i)%is_ghost) then
        read (vtkin, *) sol(2, i), sol(3, i), sol(4, i)
      end if
    end do

    do while (" <DataArray type='Float64' Name='Energy' format='ascii' NumberOfComponents='1'>" /= text(:79))
      read (vtkin, '(a)') text
    end do
    do i = 1, mesh%n_elems
      if (.not. mesh%elem(i)%is_ghost) then
        read (vtkin, *) sol(5, i)
        sol(5, i) = sol(5, i) * sol(1, i)
      end if
    end do

    close (vtkin)
  end subroutine restart_from_vtu_file
end module ns_io_module