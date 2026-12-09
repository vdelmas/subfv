module ns_euler_primitives_module
  use precision_module
  use mesh_module
  implicit none

  ! table d'air a l'equilibre (eos_type = 1 eqair5, 2 Hansen) : ln p, ln T, ln a, ln mu, ln k sur une grille
  ! uniforme en (log10 rho, log10 e), interpolee bilineairement
  integer :: tb_nr = 0, tb_ne = 0
  real(kind=DOUBLE) :: tb_lr0, tb_dlr, tb_le0, tb_dle
  real(kind=DOUBLE), dimension(:, :, :), allocatable :: tb
  ! eos_type = 2 : tableau VI de Hansen, ln(mu/mu0) et ln(k/k0) en (T, log10 p), evalue en (T, p) de la table
  integer :: tr_nT = 0, tr_np = 0
  real(kind=DOUBLE), dimension(:), allocatable :: tr_T, tr_lp
  real(kind=DOUBLE), dimension(:, :, :), allocatable :: tr_l
  real(kind=DOUBLE) :: tr_cmu, tr_ck, tr_S
  real(kind=DOUBLE), parameter :: LN10 = 2.302585092994045684_DOUBLE

contains
  pure function primit_to_conserv(w) result(u)
    use ns_global_data_module, only: gamma, eos_type
    implicit none

    real(kind=DOUBLE), dimension(5), intent(in) :: w
    real(kind=DOUBLE), dimension(5) :: u

    u(1) = w(1)
    u(2:4) = w(2:4)*w(1)
    if (eos_type /= 0) then
      u(5) = w(1)*eos_e_from_p(w(1), w(5)) + 0.5_DOUBLE*w(1)*(w(2)**2 + w(3)**2 + w(4)**2)
      return
    end if
    u(5) = w(5)/(gamma - 1) &
      + 0.5_DOUBLE*w(1)*(w(2)**2 + w(3)**2 + w(4)**2)
  end function primit_to_conserv

  pure function conserv_to_primit(u) result(w)
    use ns_global_data_module, only: gamma, eos_type
    implicit none

    real(kind=DOUBLE), dimension(5), intent(in) :: u
    real(kind=DOUBLE), dimension(5) :: w

    w(1) = u(1)
    w(2:4) = u(2:4)/u(1)
    if (eos_type /= 0) then
      w(5) = eos_p(w(1), u(5)/u(1) - 0.5_DOUBLE*(w(2)**2 + w(3)**2 + w(4)**2))
      return
    end if
    w(5) = (gamma - 1)*(u(5) &
      - 0.5_DOUBLE*w(1)*(w(2)**2 + w(3)**2 + w(4)**2))
  end function conserv_to_primit

  pure function sound_speed_w(w) result(a)
    use ns_global_data_module, only: gamma, eos_type
    implicit none

    real(kind=DOUBLE), dimension(5), intent(in) :: w
    real(kind=DOUBLE) :: a, wr, we
    integer :: i, j

    if (eos_type /= 0) then
      if (w(1) <= 0.0_DOUBLE .or. w(5) <= 0.0_DOUBLE) then
        a = tb_interp(3, w(1), eos_e_from_p(w(1), w(5)))
        return
      end if
      ! a interpole a la position de l'inversion : pas de relocalisation en (rho, e)
      call eos_invert_p(w(1), w(5), i, j, wr, we)
      a = exp((1 - wr)*((1 - we)*tb(3, i, j) + we*tb(3, i, j + 1)) &
        + wr*((1 - we)*tb(3, i + 1, j) + we*tb(3, i + 1, j + 1)))
      return
    end if
    a = sqrt(gamma*w(5)/w(1))
  end function sound_speed_w

  pure function sound_speed_u(u) result(a)
    implicit none

    real(kind=DOUBLE), dimension(5), intent(in) :: u
    real(kind=DOUBLE) :: a

    a = sound_speed_w(conserv_to_primit(u))
  end function sound_speed_u

  pure function temp_u(u) result(theta)
    use ns_global_data_module, only: gamma, Cv_p, eos_type
    implicit none

    real(kind=DOUBLE), dimension(5), intent(in) :: u
    real(kind=DOUBLE) :: theta

    real(kind=DOUBLE) :: tau

    tau = 1.0_DOUBLE/u(1)
    if (eos_type /= 0) then
      theta = tb_interp(2, u(1), u(5)*tau - 0.5_DOUBLE*dot_product(u(2:4),u(2:4))*tau**2)
      return
    end if
    theta = (u(5)*tau - 0.5_DOUBLE*dot_product(u(2:4),u(2:4))*tau**2)/Cv_p
  end function temp_u

  pure function temp_w(w) result(theta)
    implicit none

    real(kind=DOUBLE), dimension(5), intent(in) :: w
    real(kind=DOUBLE) :: theta

    theta = temp_u(primit_to_conserv(w))
  end function temp_w

  pure function mach_u(u) result(mach)
    implicit none

    real(kind=DOUBLE), dimension(5), intent(in) :: u
    real(kind=DOUBLE) :: mach

    mach = mach_w(conserv_to_primit(u))
  end function mach_u

  pure function mach_w(w) result(mach)
    implicit none

    real(kind=DOUBLE), dimension(5), intent(in) :: w
    real(kind=DOUBLE) :: mach

    mach = norm2(w(2:4))/sound_speed_w(w)
  end function mach_w

  pure function max_omega_for_positivity(U, deltaU) result(omega)
    implicit none

    real(kind=DOUBLE), dimension(5), intent(in) :: U, deltaU
    real(kind=DOUBLE) :: omega

    real(kind=DOUBLE), dimension(5) :: WS, US
    logical :: pos

    omega = 1.0_DOUBLE
    US = U + omega * deltaU
    WS = conserv_to_primit(US)
    pos = (WS(1) > 1e-17_DOUBLE .and. WS(5) > 1e-17_DOUBLE)
    do while (.not. pos .and. omega > 1e-6_DOUBLE)
      omega = omega * 0.9_DOUBLE
      US = U + omega * deltaU
      WS = conserv_to_primit(US)
      pos = (WS(1) > 1e-17_DOUBLE .and. WS(5) > 1e-17_DOUBLE)
    end do
  end function max_omega_for_positivity

  pure subroutine base_change(v1, v2, n, forward)
    implicit none

    logical, intent(in) :: forward
    real(kind=DOUBLE), dimension(3), intent(inout) :: v1, v2
    real(kind=DOUBLE), dimension(3), intent(in) :: n

    real(kind=DOUBLE) :: e1(3), e2(3), e3(3), tmp(3), norm
    real(kind=DOUBLE) :: t1(3), t2(3)

    norm = sqrt(n(1)*n(1) + n(2)*n(2) + n(3)*n(3))
    e1 = n/norm

    if (abs(e1(1)) <= abs(e1(2)) .and. abs(e1(1)) <= abs(e1(3))) then
      tmp = [1.0_DOUBLE, 0.0_DOUBLE, 0.0_DOUBLE]
    else if (abs(e1(2)) <= abs(e1(3))) then
      tmp = [0.0_DOUBLE, 1.0_DOUBLE, 0.0_DOUBLE]
    else
      tmp = [0.0_DOUBLE, 0.0_DOUBLE, 1.0_DOUBLE]
    end if

    e2 = [tmp(2)*e1(3) - tmp(3)*e1(2), &
      tmp(3)*e1(1) - tmp(1)*e1(3), &
      tmp(1)*e1(2) - tmp(2)*e1(1)]
    e2 = e2/sqrt(e2(1)*e2(1) + e2(2)*e2(2) + e2(3)*e2(3))
    e3 = [e1(2)*e2(3) - e1(3)*e2(2), &
      e1(3)*e2(1) - e1(1)*e2(3), &
      e1(1)*e2(2) - e1(2)*e2(1)]

    if (forward) then
      t1 = [v1(1)*e1(1) + v1(2)*e1(2) + v1(3)*e1(3), &
        v1(1)*e2(1) + v1(2)*e2(2) + v1(3)*e2(3), &
        v1(1)*e3(1) + v1(2)*e3(2) + v1(3)*e3(3)]
      t2 = [v2(1)*e1(1) + v2(2)*e1(2) + v2(3)*e1(3), &
        v2(1)*e2(1) + v2(2)*e2(2) + v2(3)*e2(3), &
        v2(1)*e3(1) + v2(2)*e3(2) + v2(3)*e3(3)]
    else
      t1 = [e1(1)*v1(1) + e2(1)*v1(2) + e3(1)*v1(3), &
        e1(2)*v1(1) + e2(2)*v1(2) + e3(2)*v1(3), &
        e1(3)*v1(1) + e2(3)*v1(2) + e3(3)*v1(3)]
      t2 = [e1(1)*v2(1) + e2(1)*v2(2) + e3(1)*v2(3), &
        e1(2)*v2(1) + e2(2)*v2(2) + e3(2)*v2(3), &
        e1(3)*v2(1) + e2(3)*v2(2) + e3(3)*v2(3)]
    end if

    v1 = t1
    v2 = t2
  end subroutine base_change

  function wall_normal(mesh, id_vert) result(Bp)
    use ns_global_data_module, only: bc_euler_id, BC_EULER_WALL, boundary_2d
    implicit none

    type(mesh_type), intent(in) :: mesh
    integer(kind=ENTIER), intent(in) :: id_vert

    real(kind=DOUBLE), dimension(3) :: Bp
    integer(kind=ENTIER) :: j, re
    integer(kind=ENTIER) :: id_sub_face, id_face
    real(kind=DOUBLE), dimension(3) :: norm

    Bp = 0.0_DOUBLE
    do j = 1, mesh%vert(id_vert)%n_sub_faces_neigh
      id_sub_face = mesh%vert(id_vert)%sub_face_neigh(j)
      id_face = mesh%sub_face(id_sub_face)%mesh_face
      re = mesh%face(id_face)%right_neigh
      if (re <= 0) then
        norm = mesh%sub_face(id_sub_face)%norm
        if (.not. (boundary_2d .and. abs(norm(3)) > 1e-12)) then
          if (re == 0) then
            Bp = Bp + mesh%sub_face(id_sub_face)%area*mesh%sub_face(id_sub_face)%norm
          else if (bc_euler_id(-re) == BC_EULER_WALL) then
            Bp = Bp + mesh%sub_face(id_sub_face)%area*mesh%sub_face(id_sub_face)%norm
          end if
        end if
      end if
    end do
  end function wall_normal
  ! ---------------------------------------------------------------- loi d'etat tabulee
  subroutine eos_load_table(fname, etype)
    implicit none
    character(len=*), intent(in) :: fname
    integer, intent(in) :: etype
    integer :: funit, i, j, ios
    character(len=512) :: line
    character(len=16) :: tag
    real(kind=DOUBLE) :: lr1, le1, v(5)

    ! la 1re ligne d'en-tete porte le modele : refuser une table qui ne correspond pas a eos_type
    select case (etype)
    case (1); tag = 'eqair5'
    case (2); tag = 'hansen'
    case default
      write (*, *) 'eos_load_table : eos_type inconnu ', etype
      error stop
    end select
    open (newunit=funit, file=trim(adjustl(fname)), status='old', action='read')
    read (funit, '(a)') line
    if (index(line, trim(tag)) == 0) then
      write (*, *) 'eos_load_table : ', trim(fname), ' n''est pas une table ', trim(tag), ' (eos_type = ', etype, ')'
      error stop
    end if
    do
      read (funit, '(a)') line
      if (line(1:1) /= '#') exit
    end do
    read (line, *) tb_nr, tb_ne, tb_lr0, lr1, tb_le0, le1
    tb_dlr = (lr1 - tb_lr0)/(tb_nr - 1)
    tb_dle = (le1 - tb_le0)/(tb_ne - 1)
    allocate (tb(5, tb_nr, tb_ne))
    do i = 1, tb_nr
      do j = 1, tb_ne
        read (funit, *, iostat=ios) v
        if (ios /= 0 .or. any(v <= 0.0_DOUBLE)) then
          write (*, *) 'eos_load_table : ligne invalide ', i, j, ' dans ', trim(fname)
          error stop
        end if
        tb(:, i, j) = log(v)
      end do
    end do
    if (etype == 2) then
      read (funit, *) tr_nT, tr_np
      allocate (tr_T(tr_nT), tr_lp(tr_np), tr_l(2, tr_nT, tr_np))
      read (funit, *) tr_T
      read (funit, *) tr_lp
      do i = 1, tr_nT
        do j = 1, tr_np
          read (funit, *, iostat=ios) v(1:2)
          if (ios /= 0 .or. any(v(1:2) <= 0.0_DOUBLE)) then
            write (*, *) 'eos_load_table : tableau de transport invalide ', i, j, ' dans ', trim(fname)
            error stop
          end if
          tr_l(:, i, j) = log(v(1:2))
        end do
      end do
      read (funit, *) tr_cmu, tr_ck, tr_S
    end if
    close (funit)
  end subroutine eos_load_table

  ! mu et conductivite (figee + reactive) ; eos_type = 2 : tableau de Hansen en (T, p) interpoles
  pure subroutine eos_transport(rho, e, mu, kap)
    implicit none
    real(kind=DOUBLE), intent(in) :: rho, e
    real(kind=DOUBLE), intent(out) :: mu, kap
    real(kind=DOUBLE) :: T, x, y, wx, wy, s, l(2)
    integer :: i, j

    if (tr_nT == 0) then
      mu = tb_interp(4, rho, e)
      kap = tb_interp(5, rho, e)
      return
    end if
    T = tb_interp(2, rho, e)
    ! hors du tableau : rapports geles au bord
    x = min(max(T, tr_T(1)), tr_T(tr_nT))
    y = min(max(log10(tb_interp(1, rho, e)), tr_lp(1)), tr_lp(tr_np))
    i = 1
    do while (i < tr_nT - 1 .and. tr_T(i + 1) < x)
      i = i + 1
    end do
    j = 1
    do while (j < tr_np - 1 .and. tr_lp(j + 1) < y)
      j = j + 1
    end do
    wx = (x - tr_T(i))/(tr_T(i + 1) - tr_T(i))
    wy = (y - tr_lp(j))/(tr_lp(j + 1) - tr_lp(j))
    l = (1 - wx)*((1 - wy)*tr_l(:, i, j) + wy*tr_l(:, i, j + 1)) &
      + wx*((1 - wy)*tr_l(:, i + 1, j) + wy*tr_l(:, i + 1, j + 1))
    s = sqrt(T)/(1.0_DOUBLE + tr_S/T)
    mu = tr_cmu*s*exp(l(1))
    kap = tr_ck*s*exp(l(2))
  end subroutine eos_transport

  ! maille (i, j) et poids ; hors table, la derniere maille est extrapolee lineairement
  pure subroutine tb_locate(rho, e, i, j, wr, we)
    implicit none
    real(kind=DOUBLE), intent(in) :: rho, e
    integer, intent(out) :: i, j
    real(kind=DOUBLE), intent(out) :: wr, we
    real(kind=DOUBLE) :: xr, xe

    xr = (log10(rho) - tb_lr0)/tb_dlr
    xe = (log10(e) - tb_le0)/tb_dle
    i = min(max(int(floor(xr)), 0), tb_nr - 2) + 1
    j = min(max(int(floor(xe)), 0), tb_ne - 2) + 1
    wr = xr - (i - 1)
    we = xe - (j - 1)
  end subroutine tb_locate

  ! k = 1 p, 2 T, 3 a, 4 mu, 5 conductivite
  pure function tb_interp(k, rho, e) result(f)
    implicit none
    integer, intent(in) :: k
    real(kind=DOUBLE), intent(in) :: rho, e
    real(kind=DOUBLE) :: f, wr, we
    integer :: i, j

    call tb_locate(rho, e, i, j, wr, we)
    f = exp((1 - wr)*((1 - we)*tb(k, i, j) + we*tb(k, i, j + 1)) &
      + wr*((1 - we)*tb(k, i + 1, j) + we*tb(k, i + 1, j + 1)))
  end function tb_interp

  ! p(rho, e) ; e <= 0 : prolongement gaz parfait (p < 0) pour les tests de positivite
  pure function eos_p(rho, e) result(p)
    use ns_global_data_module, only: gamma
    implicit none
    real(kind=DOUBLE), intent(in) :: rho, e
    real(kind=DOUBLE) :: p

    if (e <= 0.0_DOUBLE .or. rho <= 0.0_DOUBLE) then
      p = (gamma - 1.0_DOUBLE)*rho*e
    else
      p = tb_interp(1, rho, e)
    end if
  end function eos_p

  ! inverse exacte de l'interpolant : ln p est lineaire en log10 e dans chaque maille
  ! sortie : maille (i, j) et poids (wr, we) de (rho, e(p)), comme tb_locate
  pure subroutine eos_invert_p(rho, p, i, j, wr, we)
    implicit none
    real(kind=DOUBLE), intent(in) :: rho, p
    integer, intent(out) :: i, j
    real(kind=DOUBLE), intent(out) :: wr, we
    real(kind=DOUBLE) :: xr, lp, c0, c1
    integer :: jhi, jm

    xr = (log10(rho) - tb_lr0)/tb_dlr
    i = min(max(int(floor(xr)), 0), tb_nr - 2) + 1
    wr = xr - (i - 1)
    lp = log(p)
    j = 1; jhi = tb_ne
    do while (jhi - j > 1)
      jm = (j + jhi)/2
      if ((1 - wr)*tb(1, i, jm) + wr*tb(1, i + 1, jm) > lp) then
        jhi = jm
      else
        j = jm
      end if
    end do
    c0 = (1 - wr)*tb(1, i, j) + wr*tb(1, i + 1, j)
    c1 = (1 - wr)*tb(1, i, j + 1) + wr*tb(1, i + 1, j + 1)
    we = (lp - c0)/(c1 - c0)
  end subroutine eos_invert_p

  pure function eos_e_from_p(rho, p) result(e)
    use ns_global_data_module, only: gamma
    implicit none
    real(kind=DOUBLE), intent(in) :: rho, p
    real(kind=DOUBLE) :: e, wr, we
    integer :: i, j

    if (p <= 0.0_DOUBLE .or. rho <= 0.0_DOUBLE) then
      e = p/((gamma - 1.0_DOUBLE)*rho)
      return
    end if
    call eos_invert_p(rho, p, i, j, wr, we)
    e = exp(LN10*(tb_le0 + tb_dle*((j - 1) + we)))
  end function eos_e_from_p

  ! derivees de T(rho, e) : dT/de a rho fixe, dT/drho a e fixe (interpolant bilineaire)
  pure subroutine eos_temp_derivs(rho, e, T, T_e, T_rho)
    implicit none
    real(kind=DOUBLE), intent(in) :: rho, e
    real(kind=DOUBLE), intent(out) :: T, T_e, T_rho
    real(kind=DOUBLE) :: wr, we, dlr, dle
    integer :: i, j

    call tb_locate(rho, e, i, j, wr, we)
    T = tb_interp(2, rho, e)
    dle = (1 - wr)*(tb(2, i, j + 1) - tb(2, i, j)) + wr*(tb(2, i + 1, j + 1) - tb(2, i + 1, j))
    dlr = (1 - we)*(tb(2, i + 1, j) - tb(2, i, j)) + we*(tb(2, i + 1, j + 1) - tb(2, i, j + 1))
    T_e = T*dle/(tb_dle*log(10.0_DOUBLE)*e)
    T_rho = T*dlr/(tb_dlr*log(10.0_DOUBLE)*rho)
  end subroutine eos_temp_derivs
end module ns_euler_primitives_module
