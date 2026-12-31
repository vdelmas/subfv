module ns_euler_rs_module
  use precision_module
  use mesh_module
  use ns_euler_primitives_module
  use ns_euler_recon_module
  implicit none

  ! largest relative gap |eps*(star state) - eps*(closed form)| / eps seen by multi_point_ener
  ! since the last print_ener_diag (ns_euler_module); checks the lambda bound's formula
  real(kind=DOUBLE) :: ener_check_maxdiff = 0.0_DOUBLE
  ! entropy of the multi_point_ener* star states: sides checked, sides with p*/rho*^gamma below
  ! p/rho^gamma of their cell (relative 1e-10), and the smallest ratio (reset by print_ener_diag)
  integer(kind=8) :: ener_ent_n = 0_8, ener_ent_neg = 0_8
  real(kind=DOUBLE) :: ener_ent_min = 1.0_DOUBLE
  ! set by the caller before each multi_point_ener call: only interior sub-faces enter the
  ! entropy count (a boundary_2d z-face or a wall has v* = u = 0, rho* = rho and
  ! eps* = eps - D^2/(2 lam^2): it would count as an entropy decrease wherever p_p /= p)
  logical :: ener_ent_interior = .true.
  ! last multi_point_pressure call: eps*_l, closed form_l, eps_l, eps*_r, closed form_r, eps_r,
  ! then the work and acoustic terms of the closed form, left and right
  real(kind=DOUBLE), dimension(10) :: mpp_diag = 0.0_DOUBLE

contains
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

  ! three_wave with Dellacherie's low Mach fix (JCP 2010): p* = pbar - theta*Z*(vn_r - vn_l) in momentum and energy,
  ! Z = lam_l lam_r/(lam_l + lam_r), theta = min(1, max(|u_l|/a_l, |u_r|/a_r)).
  subroutine three_wave_dellacherie(sol_w_l, sol_w_r, n, lr_flux, sl, sr)
    implicit none

    real(kind=DOUBLE), dimension(5), intent(in) :: sol_w_l, sol_w_r
    real(kind=DOUBLE), dimension(3), intent(in) :: n
    real(kind=DOUBLE), dimension(5, 2), intent(inout) :: lr_flux
    real(kind=DOUBLE), intent(inout) :: sl, sr

    real(kind=DOUBLE) :: rhol, rhor, vn_l, vn_r, pl, pr, al, ar
    real(kind=DOUBLE) :: lambda_l, lambda_r, z, v_et, theta, dp

    call three_wave(sol_w_l, sol_w_r, n, lr_flux, sl, sr)

    rhol = sol_w_l(1)
    vn_l = dot_product(sol_w_l(2:4), n)
    pl = sol_w_l(5)
    al = sound_speed_w(sol_w_l)
    rhor = sol_w_r(1)
    vn_r = dot_product(sol_w_r(2:4), n)
    pr = sol_w_r(5)
    ar = sound_speed_w(sol_w_r)

    ! same impedances and contact velocity as three_wave
    lambda_l = max(al*rhol, sqrt(rhol*max(0.0_DOUBLE, pr - pl)), -rhol*(vn_r - vn_l))
    lambda_r = max(ar*rhor, sqrt(rhor*max(0.0_DOUBLE, pl - pr)), -rhor*(vn_r - vn_l))
    v_et = (lambda_l*vn_l + lambda_r*vn_r - (pr - pl))/(lambda_r + lambda_l)
    z = lambda_l*lambda_r/(lambda_l + lambda_r)

    theta = min(1.0_DOUBLE, max(norm2(sol_w_l(2:4))/al, norm2(sol_w_r(2:4))/ar))
    ! pressure added back: (1 - theta) times the velocity-jump part of p*
    dp = (1.0_DOUBLE - theta)*z*(vn_r - vn_l)

    lr_flux(2:4, 1) = lr_flux(2:4, 1) + dp*n
    lr_flux(5, 1) = lr_flux(5, 1) + dp*v_et
    lr_flux(:, 2) = -lr_flux(:, 1)
  end subroutine three_wave_dellacherie

  ! Reference:
  !   L. Tallois, "Enthalpy preserving Simple Riemann solvers for steady hypersonic flows",
  !   CEA-CESTA preprint, June 2026 (papers/talois.pdf), section 5.
  !
  ! Enthalpy-preserving ("MGallice-1D") variant of three_wave -- the Gallice-solver
  ! transcription of the Haenel et al. energy-flux-splitting condition. Same solver as
  ! euler_ho_module's three_wave_enthalpy_flux; see the long comment there for the derivation
  ! and the two properties checked analytically.
  !
  ! NOTE on what this is: U~ is not a Riemann solver profile for the Euler system -- its
  ! far-field state U~_l differs from the initial datum U_l -- so this is not a Godunov-type
  ! scheme built on an approximate Riemann solver. It is a conservative, consistent numerical
  ! flux whose DISSIPATION operator acts on rho*h = rho*E + p instead of rho*E, i.e. Haenel's
  ! energy-flux splitting transplanted into the Gallice wave structure. The assembly is still
  ! built on the TRUE physical flux F(U_l), never on F(U~_l), and is legitimate because
  ! sum_k Lambda_k (U~_{k+1} - U~_k) = F(U_r) - F(U_l) holds exactly with those true fluxes.
  !
  ! In short: for a steady Euler solution the total enthalpy h = e + p/rho is constant along
  ! streamlines, so h == h_inf everywhere downstream of a uniform inflow, shocks included.
  ! three_wave above (like HLLC/Roe/Rusanov) does not reproduce that discretely and leaves an h
  ! undershoot inside a stationary shock, which pollutes the energy distribution of the whole
  ! subsonic pocket behind a bow shock -- and, for Navier-Stokes, any boundary-layer criterion
  ! based on total enthalpy.
  !
  ! The change is purely a change of the variable the Simple solver is written in: same 3-wave
  ! structure, same Lagrangian slopes lambda_l/lambda_r, same v_et, same rho_et, but the energy
  ! slot of EVERY state of the solver -- the two outer states sol_l/sol_r as well as the two
  ! star states -- carries rho*h instead of rho*e. The physical fluxes fl/fr stay the true Euler
  ! fluxes, so only the dissipation term changes. With h_l = h_r = h_inf every energy component
  ! is then h_inf times the matching density component, and the assembly factors exactly as
  ! flux(5) = h_inf * flux(1): Haenel's condition, i.e. total enthalpy transported as a passive
  ! scalar and preserved through a stationary shock to machine precision.
  !
  ! Caveat at second order: the paper additionally reconstructs h itself and feeds the
  ! reconstructed h to the solver. Here h is rebuilt from the reconstructed (rho, u, p), so with
  ! second_order=.true. the reconstruction errors of rho/u/p no longer cancel exactly and h is
  ! preserved only to truncation order. At first order the preservation is exact.
  !
  ! Entropy stability is NOT claimed: as for flux vector splitting schemes, no slope condition is
  ! known that guarantees it for this modification (Tallois, Remark 3).
  subroutine three_wave_enthalpy(sol_w_l, sol_w_r, n, lr_flux, sl, sr)
    implicit none

    real(kind=DOUBLE), dimension(5), intent(in) :: sol_w_l, sol_w_r
    real(kind=DOUBLE), dimension(3), intent(in) :: n
    real(kind=DOUBLE), dimension(5) :: sol_l, sol_r
    real(kind=DOUBLE), dimension(5, 2), intent(inout) :: lr_flux
    real(kind=DOUBLE), intent(inout) :: sl, sr

    real(kind=DOUBLE) :: rhol, rhor, vn_l, vn_r
    real(kind=DOUBLE) :: pl, pr, rhol_et, rhor_et
    real(kind=DOUBLE) :: v_et, el, er, al, ar, hl, hr
    real(kind=DOUBLE) :: v_bar
    real(kind=DOUBLE) :: lambda_l, lambda_r
    real(kind=DOUBLE), dimension(5) :: fl, fr, sol_l_et, sol_r_et
    real(kind=DOUBLE), dimension(5) :: sol_l_h, sol_r_h

    rhol = sol_w_l(1)
    vn_l = dot_product(sol_w_l(2:4), n)
    pl = sol_w_l(5)
    sol_l = primit_to_conserv(sol_w_l)
    el = sol_l(5)/rhol
    al = sound_speed_w(sol_w_l)
    hl = el + pl/rhol

    rhor = sol_w_r(1)
    vn_r = dot_product(sol_w_r(2:4), n)
    pr = sol_w_r(5)
    sol_r = primit_to_conserv(sol_w_r)
    er = sol_r(5)/rhor
    ar = sound_speed_w(sol_w_r)
    hr = er + pr/rhor

    fl(1)   = vn_l*sol_l(1)
    fl(2:4) = vn_l*sol_l(2:4) + pl*n
    fl(5)   = (sol_l(5) + pl)*vn_l

    fr(1)   = vn_r*sol_r(1)
    fr(2:4) = vn_r*sol_r(2:4) + pr*n
    fr(5)   = (sol_r(5) + pr)*vn_r

    ! The solver's own outer states: sol_l/sol_r with the energy slot replaced by rho*h.
    ! These -- not sol_l/sol_r -- are what the dissipation term must difference.
    sol_l_h(1:4) = sol_l(1:4); sol_l_h(5) = rhol*hl
    sol_r_h(1:4) = sol_r(1:4); sol_r_h(5) = rhor*hr

    lambda_l = max(al*rhol, sqrt(rhol*max(0.0_DOUBLE, pr - pl)), -rhol*(vn_r - vn_l))
    lambda_r = max(ar*rhor, sqrt(rhor*max(0.0_DOUBLE, pl - pr)), -rhor*(vn_r - vn_l))
    v_bar = (lambda_l*vn_l + lambda_r*vn_r - (pr - pl))/(lambda_r + lambda_l)
    v_et = v_bar

    rhol_et = 1.0_DOUBLE/(1.0_DOUBLE/rhol + (v_et - vn_l)/lambda_l)
    sol_l_et(1)   = rhol_et
    sol_l_et(2:4) = rhol_et*(sol_w_l(2:4) + (v_et - vn_l)*n)
    sol_l_et(5)   = rhol_et*hl

    rhor_et = 1.0_DOUBLE/(1.0_DOUBLE/rhor + (vn_r - v_et)/lambda_r)
    sol_r_et(1)   = rhor_et
    sol_r_et(2:4) = rhor_et*(sol_w_r(2:4) + (v_et - vn_r)*n)
    sol_r_et(5)   = rhor_et*hr

    sl = vn_l - lambda_l/rhol
    sr = vn_r + lambda_r/rhor

    lr_flux(:, 1) = 0.5_DOUBLE*(fl + fr) - 0.5_DOUBLE* &
      (abs(sl)*(sol_l_et - sol_l_h) + &
      abs(v_et)*(sol_r_et - sol_l_et) + &
      abs(sr)*(sol_r_h - sol_r_et))

    lr_flux(:, 2) = -lr_flux(:, 1)
  end subroutine three_wave_enthalpy

  ! Reference:
  !   L. Tallois, "Enthalpy preserving Simple Riemann solvers for steady hypersonic flows",
  !   CEA-CESTA preprint, June 2026 (papers/talois.pdf), section 5.
  !
  ! Enthalpy-preserving solver written as a GENUINE simple Riemann solver: the two outer states
  ! are the true conservative data (rho, rho*u, rho*E), so the solver satisfies the
  ! Harten-Lax-van Leer consistency condition obtained by integrating the conservation law over
  ! an x-t control volume, and only the two star states are free.
  !
  ! Why this exists. three_wave_enthalpy assembles its dissipation on states whose energy slot
  ! carries rho*h; its far-field states therefore differ from the Riemann data by (0,0,0,0,p).
  ! Integrating the conservation law over [x_l, x_r] x [0, dt] gives
  !     int W dx = x_r U_r - x_l U_l - dt [f(U_r) - f(U_l)],
  ! and Abel summation of the left-hand side leaves, for that solver, the extra requirement
  ! Lambda_max (U~_r - U_r) = Lambda_min (U~_l - U_l), i.e. Lambda_max p_r = Lambda_min p_l --
  ! impossible, since the integration bounds are arbitrary outside the fan. (Measured: the
  ! residual of that condition is 5.8 for one choice of bounds and 19.0 for another, against
  ! 0 for the classical solver whatever the bounds.) So three_wave_enthalpy is a valid
  ! conservative, consistent numerical FLUX, but not a Godunov-type scheme built on a Riemann
  ! solver -- it is Haenel's energy-flux splitting in the Gallice wave structure.
  !
  ! The construction here recovers the Riemann-solver reading. With the true outer states, the
  ! mass and momentum components of the consistency condition are already satisfied by Gallice's
  ! own rho*_s and u*_s, so only the two star ENERGIES E2, E3 are free, and exactly two scalar
  ! conditions are imposed on them:
  !
  !   (I)   sum_k Lambda_k  dE_k = f_r(5) - f_l(5)   -- consistency with the integral form
  !   (II)  sum_k |Lambda_k| dE_k = D5               -- D5 = the energy dissipation of
  !                                                     three_wave_enthalpy, which is what
  !                                                     enforces Haenel's condition
  !
  ! Two equations, two unknowns. An earlier attempt additionally demanded h*_s = h_s, which
  ! over-constrained the system (three conditions for two unknowns) and broke both (I) and
  ! Haenel -- and measured WORSE than the baseline three_wave on the M=20 cylinder (median
  ! |H-h_inf|/h_inf of 3.7e-3 against 1.3e-13, the uniform supersonic upstream no longer being
  ! preserved because the flux was no longer upwind there).
  !
  ! The 2x2 determinant vanishes exactly when the three speeds share a sign, i.e. when the fan
  ! does not straddle the face. The flux is then the pure upwind flux whatever the star
  ! energies, and the two rows are proportional, so any solution of (I) will do: the baseline
  ! Gallice star energies are used, which satisfy (I) by construction.
  !
  ! Verified numerically on the implemented expressions (600 random state pairs): the flux is
  ! identical to three_wave_enthalpy to round-off (2.7e-15 relative); the x-t integral
  ! consistency residual is 6.9e-15 FOR ANY integration bounds; Haenel's condition holds to
  ! 2.6e-14; F(U,U) = Fn(U) exactly; and the flux reduces to the upwind flux on a fully
  ! supersonic face. In other words this solver and three_wave_enthalpy are the same scheme --
  ! which is what settles the question: that flux IS the flux of a Godunov-type scheme whose
  ! outer states are the Riemann data. Prefer three_wave_enthalpy in production (same answer,
  ! no 2x2 solve); keep this one as the formal justification.
  subroutine three_wave_enthalpy2(sol_w_l, sol_w_r, n, lr_flux, sl, sr)
    implicit none

    real(kind=DOUBLE), dimension(5), intent(in) :: sol_w_l, sol_w_r
    real(kind=DOUBLE), dimension(3), intent(in) :: n
    real(kind=DOUBLE), dimension(5) :: sol_l, sol_r
    real(kind=DOUBLE), dimension(5, 2), intent(inout) :: lr_flux
    real(kind=DOUBLE), intent(inout) :: sl, sr

    real(kind=DOUBLE) :: rhol, rhor, vn_l, vn_r
    real(kind=DOUBLE) :: pl, pr, rhol_et, rhor_et
    real(kind=DOUBLE) :: v_et, el, er, al, ar, hl, hr
    real(kind=DOUBLE) :: v_bar, pl_bar, pr_bar
    real(kind=DOUBLE) :: lambda_l, lambda_r
    real(kind=DOUBLE) :: aa, bb, cc, abs_a, abs_b, abs_c
    real(kind=DOUBLE) :: e1, e4, e2, e3, d5, det, r1, r2, m11, m12, m21, m22
    real(kind=DOUBLE), dimension(5) :: fl, fr, sol_l_et, sol_r_et

    rhol = sol_w_l(1)
    vn_l = dot_product(sol_w_l(2:4), n)
    pl = sol_w_l(5)
    sol_l = primit_to_conserv(sol_w_l)
    el = sol_l(5)/rhol
    al = sound_speed_w(sol_w_l)
    hl = el + pl/rhol

    rhor = sol_w_r(1)
    vn_r = dot_product(sol_w_r(2:4), n)
    pr = sol_w_r(5)
    sol_r = primit_to_conserv(sol_w_r)
    er = sol_r(5)/rhor
    ar = sound_speed_w(sol_w_r)
    hr = er + pr/rhor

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
    rhor_et = 1.0_DOUBLE/(1.0_DOUBLE/rhor + (vn_r - v_et)/lambda_r)
    pr_bar = pr + lambda_r*(v_et - vn_r)

    sl = vn_l - lambda_l/rhol
    sr = vn_r + lambda_r/rhor

    aa = sl; bb = v_et; cc = sr
    abs_a = abs(aa); abs_b = abs(bb); abs_c = abs(cc)

    ! Outer energies are the TRUE ones; that is the whole point of this variant.
    e1 = sol_l(5)
    e4 = sol_r(5)

    ! D5: the energy dissipation of three_wave_enthalpy, i.e. the mass dissipation weighted by h.
    d5 = abs_a*(rhol_et*hl - rhol*hl) &
       + abs_b*(rhor_et*hr - rhol_et*hl) &
       + abs_c*(rhor*hr - rhor_et*hr)

    m11 = aa - bb;        m12 = bb - cc
    m21 = abs_a - abs_b;  m22 = abs_b - abs_c
    r1 = (fr(5) - fl(5)) + aa*e1 - cc*e4
    r2 = d5 + abs_a*e1 - abs_c*e4
    det = m11*m22 - m12*m21

    if (abs(det) > 1.0e-12_DOUBLE*max(1.0_DOUBLE, max(abs(m11), abs(m12))**2)) then
      e2 = ( r1*m22 - m12*r2) / det
      e3 = ( m11*r2 - r1*m21) / det
    else
      ! Fan entirely on one side of the face: rows proportional, flux is the upwind flux
      ! regardless. Baseline Gallice star energies satisfy (I) by construction.
      e2 = rhol_et*(el + (pl*vn_l - pl_bar*v_et)/lambda_l)
      e3 = rhor_et*(er + (pr_bar*v_et - pr*vn_r)/lambda_r)
    end if

    sol_l_et(1)   = rhol_et
    sol_l_et(2:4) = rhol_et*(sol_w_l(2:4) + (v_et - vn_l)*n)
    sol_l_et(5)   = e2

    sol_r_et(1)   = rhor_et
    sol_r_et(2:4) = rhor_et*(sol_w_r(2:4) + (v_et - vn_r)*n)
    sol_r_et(5)   = e3

    lr_flux(:, 1) = 0.5_DOUBLE*(fl + fr) - 0.5_DOUBLE* &
      (abs(sl)*(sol_l_et - sol_l) + &
      abs(v_et)*(sol_r_et - sol_l_et) + &
      abs(sr)*(sol_r - sol_r_et))

    lr_flux(:, 2) = -lr_flux(:, 1)
  end subroutine three_wave_enthalpy2

  subroutine modified_three_wave(sol_w_l, sol_w_r, n, lr_flux, sl, sr)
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
    real(kind=DOUBLE) :: lambda_l, lambda_r, tang_coeff, tang_energy
    real(kind=DOUBLE), dimension(3) :: vt_l, vt_r, vt_et, dvt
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

    vt_l = sol_w_l(2:4) - vn_l*n
    vt_r = sol_w_r(2:4) - vn_r*n
    vt_et = (lambda_l*vt_l + lambda_r*vt_r)/(lambda_l + lambda_r)
    dvt = vt_r - vt_l

    tang_coeff = -lambda_l*lambda_r/(lambda_l + lambda_r)
    tang_energy = tang_coeff*dot_product(dvt, vt_et)

    rhol_et = 1.0_DOUBLE/(1.0_DOUBLE/rhol + (v_et - vn_l)/lambda_l)
    pl_bar = pl - lambda_l*(v_et - vn_l)

    sol_l_et(1)   = rhol_et
    sol_l_et(2:4) = rhol_et*(v_et*n + vt_et)
    sol_l_et(5)   = rhol_et*(el + (pl*vn_l - pl_bar*v_et - tang_energy)/lambda_l)

    rhor_et = 1.0_DOUBLE/(1.0_DOUBLE/rhor + (vn_r - v_et)/lambda_r)
    pr_bar = pr + lambda_r*(v_et - vn_r)

    sol_r_et(1)   = rhor_et
    sol_r_et(2:4) = rhor_et*(v_et*n + vt_et)
    sol_r_et(5)   = rhor_et*(er + (pr_bar*v_et - pr*vn_r + tang_energy)/lambda_r)

    sl = vn_l - lambda_l/rhol
    sr = vn_r + lambda_r/rhor

    lr_flux(:, 1) = 0.5_DOUBLE*(fl + fr) - 0.5_DOUBLE* &
      (abs(sl)*(sol_l_et - sol_l) + &
      abs(v_et)*(sol_r_et - sol_l_et) + &
      abs(sr)*(sol_r - sol_r_et))

    lr_flux(:, 2) = -lr_flux(:, 1)
  end subroutine modified_three_wave

  subroutine two_wave(sol_w_l, sol_w_r, n, lr_flux, sl, sr)
    implicit none

    real(kind=DOUBLE), dimension(5), intent(in) :: sol_w_l, sol_w_r
    real(kind=DOUBLE), dimension(3), intent(in) :: n
    real(kind=DOUBLE), dimension(5) :: sol_l, sol_r
    real(kind=DOUBLE), dimension(5, 2), intent(inout) :: lr_flux
    real(kind=DOUBLE), intent(inout) :: sl, sr

    real(kind=DOUBLE) :: rhol, rhor, vn_l, vn_r, pl, pr, &
      al, ar, lambda_l, lambda_r
    real(kind=DOUBLE), dimension(5) :: fl, fr, sol_et

    rhol = sol_w_l(1)
    vn_l = dot_product(sol_w_l(2:4), n)
    pl = sol_w_l(5)
    al = sound_speed_w(sol_w_l)
    sol_l = primit_to_conserv(sol_w_l)

    rhor = sol_w_r(1)
    vn_r = dot_product(sol_w_r(2:4), n)
    pr = sol_w_r(5)
    ar = sound_speed_w(sol_w_r)
    sol_r = primit_to_conserv(sol_w_r)

    fl(1)   = vn_l*sol_l(1)
    fl(2:4) = vn_l*sol_l(2:4) + pl*n
    fl(5)   = (sol_l(5) + pl)*vn_l

    fr(1)   = vn_r*sol_r(1)
    fr(2:4) = vn_r*sol_r(2:4) + pr*n
    fr(5)   = (sol_r(5) + pr)*vn_r

    lambda_l = max(al*rhol, sqrt(rhol*max(0.0_DOUBLE, pr - pl)), -rhol*(vn_r - vn_l))
    lambda_r = max(ar*rhor, sqrt(rhor*max(0.0_DOUBLE, pl - pr)), -rhor*(vn_r - vn_l))

    sl = vn_l - lambda_l/rhol
    sr = vn_r + lambda_r/rhor

    sol_et = (sr*sol_r - sl*sol_l - (fr - fl))/(sr - sl)

    lr_flux(:, 1) = 0.5_DOUBLE*(fl + fr) &
      - 0.5_DOUBLE*(abs(sl)*(sol_et - sol_l) + abs(sr)*(sol_r - sol_et))
    lr_flux(:, 2) = -lr_flux(:, 1)
  end subroutine two_wave

  subroutine multi_point(sol_w_l, sol_w_r, n, lr_flux, vn_nodal, &
      lambda_l, lambda_r, sl, sr)
    implicit none

    real(kind=DOUBLE), intent(in) :: vn_nodal
    real(kind=DOUBLE), dimension(5), intent(in) :: sol_w_l, sol_w_r
    real(kind=DOUBLE), dimension(3), intent(in) :: n
    real(kind=DOUBLE), dimension(5) :: sol_l, sol_r
    real(kind=DOUBLE), intent(inout) :: lambda_l, lambda_r
    real(kind=DOUBLE), dimension(5, 2), intent(inout) :: lr_flux
    real(kind=DOUBLE), intent(inout) :: sl, sr

    real(kind=DOUBLE) :: rhol, rhor, vn_l, vn_r
    real(kind=DOUBLE) :: pl, pr, rhol_et, rhor_et
    real(kind=DOUBLE) :: v_et, el, er
    real(kind=DOUBLE) :: v_bar, pl_bar, pr_bar
    real(kind=DOUBLE), dimension(5) :: fl, fr
    real(kind=DOUBLE), dimension(5) :: sol_l_et, sol_r_et

    rhol = sol_w_l(1)
    vn_l = dot_product(sol_w_l(2:4), n)
    pl = sol_w_l(5)
    sol_l = primit_to_conserv(sol_w_l)
    el = sol_l(5)/rhol

    rhor = sol_w_r(1)
    vn_r = dot_product(sol_w_r(2:4), n)
    pr = sol_w_r(5)
    sol_r = primit_to_conserv(sol_w_r)
    er = sol_r(5)/rhor

    fl(1)   = vn_l*sol_l(1)
    fl(2:4) = vn_l*sol_l(2:4) + pl*n
    fl(5)   = (sol_l(5) + pl)*vn_l

    fr(1)   = vn_r*sol_r(1)
    fr(2:4) = vn_r*sol_r(2:4) + pr*n
    fr(5)   = (sol_r(5) + pr)*vn_r

    v_bar = (lambda_l*vn_l + lambda_r*vn_r - (pr - pl))/(lambda_r + lambda_l)

    v_et = vn_nodal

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

    if (rhol_et < 0.0_DOUBLE .or. rhor_et < 0.0_DOUBLE) then
      print *, "Negative specific volume MPCC !", rhol_et, rhor_et
      print*, rhol, rhor
      print*, lambda_l, lambda_r
      print*, sol_l_et(2:4)/rhol_et
      print*, sol_r_et(2:4)/rhor_et
      print*,"R"
      print*, 1.0_DOUBLE/rhor, (vn_r - v_et)/lambda_r
      error stop
    end if

    sl = vn_l - lambda_l/rhol
    sr = vn_r + lambda_r/rhor

    lr_flux(:, 1) = 0.5_DOUBLE*(fl + fr) - 0.5_DOUBLE* &
      (abs(sl)*(sol_l_et - sol_l) + &
      abs(v_et)*(sol_r_et - sol_l_et) + &
      abs(sr)*(sol_r - sol_r_et)) &
      - 0.5_DOUBLE*(pr_bar - pl_bar)* &
      (/0.0_DOUBLE, n, v_et/)

    lr_flux(:, 2) = 0.5_DOUBLE*(fl + fr) - 0.5_DOUBLE* &
      (abs(sl)*(sol_l_et - sol_l) + &
      abs(v_et)*(sol_r_et - sol_l_et) + &
      abs(sr)*(sol_r - sol_r_et)) &
      + 0.5_DOUBLE*(pr_bar - pl_bar)* &
      (/0.0_DOUBLE, n, v_et/)

    lr_flux(:, 2) = -lr_flux(:, 2)
  end subroutine multi_point


  ! Eulerian port of the Lagrangian 'vp_pp_ep' scheme in the multi_point form (Vincent's
  ! specification): the Euler flux in each star region is
  !     F_s* = v* U_s* + L_s*,   v* = v_p.n,   L_s* = (0, p_p n, (pv)_s*)
  ! where p_p is the NODAL pressure and (pv)_s* the one-sided sub-face energy flux built on
  ! the NODAL energy e_p (both computed by the caller, compute_rhs_around_vert).
  !
  ! What multi_point actually does, derived from its own expression: with
  ! L_s^cl = (0, pbar_s n, pbar_s v*), pbar_l = p_l - lambda_l (v* - v_l),
  ! pbar_r = p_r + lambda_r (v* - v_r), its two fluxes are exactly F^- = A + L_l^cl and
  ! F^+ = A + L_r^cl, with A the advective part upwinded on the region holding xi = 0:
  !     s_l >= 0       : A = F(U_l) - L_l      s_l < 0 <= v* : A = v* U_l*
  !     v* < 0 < s_r   : A = v* U_r*           s_r <= 0      : A = F(U_r) - L_r
  ! Its "non-classical" term -/+ 1/2 (pbar_r - pbar_l)(0, n, v*) is nothing but
  ! 1/2 (L_r - L_l). Each side thus receives the upwinded advection plus ITS OWN Lagrangian
  ! part. This routine keeps A and the star states U_s* of multi_point unchanged (they carry
  ! normal velocity v*, as the advection v* U_s* requires) and only swaps L_s. With
  ! p_nodal = pbar and pv_s = pbar_s v* it reproduces multi_point.
  ! Momentum: p_p is single-valued, so the non-classical momentum term vanishes and
  ! sum_f A p_p n = 0 at the node. Energy: (pv)_r* - (pv)_l* telescopes by definition of e_p.
  subroutine multi_point_ener(sol_w_l, sol_w_r, n, lr_flux, vn_nodal, &
      lambda_l, lambda_r, sl, sr, p_nodal, pv_l, pv_r)
    implicit none

    real(kind=DOUBLE), intent(in) :: vn_nodal, p_nodal, pv_l, pv_r
    real(kind=DOUBLE), dimension(5), intent(in) :: sol_w_l, sol_w_r
    real(kind=DOUBLE), dimension(3), intent(in) :: n
    real(kind=DOUBLE), intent(inout) :: lambda_l, lambda_r
    real(kind=DOUBLE), dimension(5, 2), intent(inout) :: lr_flux
    real(kind=DOUBLE), intent(inout) :: sl, sr

    real(kind=DOUBLE) :: rhol, rhor, vn_l, vn_r, pl, pr
    real(kind=DOUBLE) :: v_et
    real(kind=DOUBLE), dimension(5) :: sol_l, sol_r, fl, fr
    real(kind=DOUBLE), dimension(5) :: sol_l_et, sol_r_et, lag_l, lag_r, fm

    rhol = sol_w_l(1)
    vn_l = dot_product(sol_w_l(2:4), n)
    pl = sol_w_l(5)
    sol_l = primit_to_conserv(sol_w_l)

    rhor = sol_w_r(1)
    vn_r = dot_product(sol_w_r(2:4), n)
    pr = sol_w_r(5)
    sol_r = primit_to_conserv(sol_w_r)

    fl(1)   = vn_l*sol_l(1)
    fl(2:4) = vn_l*sol_l(2:4) + pl*n
    fl(5)   = (sol_l(5) + pl)*vn_l

    fr(1)   = vn_r*sol_r(1)
    fr(2:4) = vn_r*sol_r(2:4) + pr*n
    fr(5)   = (sol_r(5) + pr)*vn_r

    v_et = vn_nodal

    sl = vn_l - lambda_l/rhol
    sr = vn_r + lambda_r/rhor

    lag_l(1) = 0.0_DOUBLE
    lag_l(2:4) = p_nodal*n
    lag_l(5) = pv_l
    lag_r(1) = 0.0_DOUBLE
    lag_r(2:4) = p_nodal*n
    lag_r(5) = pv_r

    ! Star states DERIVED from the new Lagrangian flux (Vincent's option A): Rankine-Hugoniot
    ! across s_l and s_r with the star-region flux F_s* = v* U_s* + L_s*,
    !     v* U_l* + L_l - F(U_l) = s_l (U_l* - U_l)  ->  U_l* = (F(U_l) - s_l U_l - L_l)/(v* - s_l)
    !     F(U_r) - v* U_r* - L_r = s_r (U_r - U_r*)  ->  U_r* = (s_r U_r - F(U_r) + L_r)/(s_r - v*)
    ! The mass component is that of multi_point (L carries no mass). The normal velocity of
    ! U_l* is u_l + (p_l - p_p)/lambda_l, which equals v* only for p_p = pbar_l: imposing both
    ! u*.n = v* and RH on the momentum forces pbar_l on the left and pbar_r on the right, and
    ! the non-classical term 1/2 (pbar_r - pbar_l) of multi_point measures exactly that
    ! incompatibility. Keeping multi_point's star states with the new L (first version)
    ! broke RH across s_l/s_r and lost positivity at the first strong shock. With
    ! p_nodal = pbar_s and pv_s = pbar_s v* these ARE multi_point's star states.
    if (v_et - sl <= 0.0_DOUBLE .or. sr - v_et <= 0.0_DOUBLE) then
      print *, "Negative specific volume MPENER !", sl, v_et, sr
      error stop
    end if
    sol_l_et = (fl - sl*sol_l - lag_l)/(v_et - sl)
    sol_r_et = (sr*sol_r - fr + lag_r)/(sr - v_et)

    ! check of the closed-form star internal energy used by the lambda bound (caller):
    ! eps*_s computed from the star state vs eps_s + B_s/lambda_s - D_s^2/(2 lambda_s^2)
    block
      real(kind=DOUBLE) :: e_star, e_form, eps_c
      eps_c = sol_l(5)/rhol - 0.5_DOUBLE*dot_product(sol_w_l(2:4), sol_w_l(2:4))
      e_star = (sol_l_et(5) - 0.5_DOUBLE*dot_product(sol_l_et(2:4), sol_l_et(2:4))/sol_l_et(1))/sol_l_et(1)
      e_form = eps_c + (p_nodal*vn_l - pv_l)/lambda_l - 0.5_DOUBLE*(pl - p_nodal)**2/lambda_l**2
      ener_check_maxdiff = max(ener_check_maxdiff, abs(e_star - e_form)/max(abs(eps_c), 1e-300_DOUBLE))
      eps_c = sol_r(5)/rhor - 0.5_DOUBLE*dot_product(sol_w_r(2:4), sol_w_r(2:4))
      e_star = (sol_r_et(5) - 0.5_DOUBLE*dot_product(sol_r_et(2:4), sol_r_et(2:4))/sol_r_et(1))/sol_r_et(1)
      e_form = eps_c + (pv_r - p_nodal*vn_r)/lambda_r - 0.5_DOUBLE*(pr - p_nodal)**2/lambda_r**2
      ener_check_maxdiff = max(ener_check_maxdiff, abs(e_star - e_form)/max(abs(eps_c), 1e-300_DOUBLE))
    end block
    ! entropy of the two star states against their cell: s = p/rho^gamma = (gamma-1) eps rho^(1-gamma)
    if (ener_ent_interior) then
    block
      use ns_global_data_module, only: gamma
      real(kind=DOUBLE) :: e_star, r_ent
      e_star = (sol_l_et(5) - 0.5_DOUBLE*dot_product(sol_l_et(2:4), sol_l_et(2:4))/sol_l_et(1))/sol_l_et(1)
      r_ent = (gamma - 1.0_DOUBLE)*e_star*sol_l_et(1)**(1.0_DOUBLE - gamma)/(pl/rhol**gamma)
      ener_ent_n = ener_ent_n + 1
      if (r_ent < 1.0_DOUBLE - 1e-10_DOUBLE) ener_ent_neg = ener_ent_neg + 1
      ener_ent_min = min(ener_ent_min, r_ent)
      e_star = (sol_r_et(5) - 0.5_DOUBLE*dot_product(sol_r_et(2:4), sol_r_et(2:4))/sol_r_et(1))/sol_r_et(1)
      r_ent = (gamma - 1.0_DOUBLE)*e_star*sol_r_et(1)**(1.0_DOUBLE - gamma)/(pr/rhor**gamma)
      ener_ent_n = ener_ent_n + 1
      if (r_ent < 1.0_DOUBLE - 1e-10_DOUBLE) ener_ent_neg = ener_ent_neg + 1
      ener_ent_min = min(ener_ent_min, r_ent)
    end block
    end if

    if (sl >= 0.0_DOUBLE) then
      fm = fl
    else if (v_et >= 0.0_DOUBLE) then
      fm = v_et*sol_l_et + lag_l
    else if (sr > 0.0_DOUBLE) then
      fm = v_et*sol_r_et + lag_l
    else
      fm = fr - (lag_r - lag_l)
    end if

    lr_flux(:, 1) = fm
    lr_flux(:, 2) = -(fm + (lag_r - lag_l))
  end subroutine multi_point_ener

  ! Reference:
  !   L. Tallois, "Enthalpy preserving Simple Riemann solvers for steady hypersonic flows",
  !   CEA-CESTA preprint, June 2026 (papers/talois.pdf), section 5.
  !
  ! Enthalpy-preserving ("MGallice-2D") variant of multi_point.
  !
  ! multi_point above is the paper's multidimensional Gallice-2D solver: the same
  ! Simple solver as three_wave except that the intermediate normal velocity is the NODAL
  ! velocity projected on the face (v_et = vn_nodal, from the unconventional consistency
  ! condition (9)) rather than the face value v_bar. Because the two one-sided fluxes around a
  ! node are then not opposite, multi_point carries the extra non-classical term
  ! -/+ 1/2 (pr_bar - pl_bar) (0, n, v_et).
  !
  ! The modification is the same as in three_wave_enthalpy: the energy slot of EVERY state of
  ! the solver -- the two outer states and the two star states -- carries rho*h instead of
  ! rho*e, physical fluxes fl/fr untouched. Nothing else changes: the slopes lambda_l/lambda_r
  ! and the nodal velocity (compute_lambdas_and_solve_nodal_velocity, i.e. the paper's linear
  ! system (16)) involve no energy and are reused as-is.
  !
  ! ONE EXTRA CHANGE the 1D case does not have, and it is not a detail: the non-classical term
  ! loses its energy component. That term is 1/2 [ sum_k Lambda_k dU_k - (fr - fl) ], the defect
  ! of the solver from the classical integral-form consistency. Rewriting the solver in rho*h
  ! makes every energy state equal to (its own density state) x h_{l or r}, and the density
  ! components telescope to rho_r vn_r - rho_l vn_l, so the energy defect collapses to
  !
  !     sum_k Lambda_k dU~_k (5) - (fr(5) - fl(5)) = 0   exactly,
  !
  ! whereas for multi_point it is -(pr_bar - pl_bar) v_et. The momentum defect is unchanged at
  ! -(pr_bar - pl_bar) n, since the momentum states are the same. Hence the correction vector
  ! below is (0, n, 0), NOT (0, n, v_et) -- keeping the v_et component would reintroduce a
  ! one-sided energy dissipation and destroy the preservation property.
  !
  ! With that, if h_l = h_r = h_inf every energy component is h_inf times the matching density
  ! component in BOTH the symmetric part and the correction, so flux(5) = h_inf * flux(1) on
  ! each side of the face: Haenel's condition, i.e. total enthalpy preserved through a
  ! stationary shock to machine precision. Same order >= 2 caveat and same absence of an
  ! entropy-stability guarantee as three_wave_enthalpy -- see the comment there.
  subroutine multi_point_enthalpy(sol_w_l, sol_w_r, n, lr_flux, vn_nodal, &
      lambda_l, lambda_r, sl, sr)
    implicit none

    real(kind=DOUBLE), intent(in) :: vn_nodal
    real(kind=DOUBLE), dimension(5), intent(in) :: sol_w_l, sol_w_r
    real(kind=DOUBLE), dimension(3), intent(in) :: n
    real(kind=DOUBLE), dimension(5) :: sol_l, sol_r
    real(kind=DOUBLE), intent(inout) :: lambda_l, lambda_r
    real(kind=DOUBLE), dimension(5, 2), intent(inout) :: lr_flux
    real(kind=DOUBLE), intent(inout) :: sl, sr

    real(kind=DOUBLE) :: rhol, rhor, vn_l, vn_r
    real(kind=DOUBLE) :: pl, pr, rhol_et, rhor_et
    real(kind=DOUBLE) :: v_et, el, er, hl, hr
    real(kind=DOUBLE) :: pl_bar, pr_bar
    real(kind=DOUBLE), dimension(5) :: fl, fr
    real(kind=DOUBLE), dimension(5) :: sol_l_et, sol_r_et, sol_l_h, sol_r_h
    real(kind=DOUBLE), dimension(5) :: sym_flux, nonclassical

    rhol = sol_w_l(1)
    vn_l = dot_product(sol_w_l(2:4), n)
    pl = sol_w_l(5)
    sol_l = primit_to_conserv(sol_w_l)
    el = sol_l(5)/rhol
    hl = el + pl/rhol

    rhor = sol_w_r(1)
    vn_r = dot_product(sol_w_r(2:4), n)
    pr = sol_w_r(5)
    sol_r = primit_to_conserv(sol_w_r)
    er = sol_r(5)/rhor
    hr = er + pr/rhor

    fl(1)   = vn_l*sol_l(1)
    fl(2:4) = vn_l*sol_l(2:4) + pl*n
    fl(5)   = (sol_l(5) + pl)*vn_l

    fr(1)   = vn_r*sol_r(1)
    fr(2:4) = vn_r*sol_r(2:4) + pr*n
    fr(5)   = (sol_r(5) + pr)*vn_r

    ! The solver's own outer states: sol_l/sol_r with the energy slot replaced by rho*h.
    sol_l_h(1:4) = sol_l(1:4); sol_l_h(5) = rhol*hl
    sol_r_h(1:4) = sol_r(1:4); sol_r_h(5) = rhor*hr

    v_et = vn_nodal

    rhol_et = 1.0_DOUBLE/(1.0_DOUBLE/rhol + (v_et - vn_l)/lambda_l)
    pl_bar = pl - lambda_l*(v_et - vn_l)

    sol_l_et(1)   = rhol_et
    sol_l_et(2:4) = rhol_et*(sol_w_l(2:4) + (v_et - vn_l)*n)
    sol_l_et(5)   = rhol_et*hl

    rhor_et = 1.0_DOUBLE/(1.0_DOUBLE/rhor + (vn_r - v_et)/lambda_r)
    pr_bar = pr + lambda_r*(v_et - vn_r)

    sol_r_et(1)   = rhor_et
    sol_r_et(2:4) = rhor_et*(sol_w_r(2:4) + (v_et - vn_r)*n)
    sol_r_et(5)   = rhor_et*hr

    if (rhol_et < 0.0_DOUBLE .or. rhor_et < 0.0_DOUBLE) then
      print *, "Negative specific volume MPCC (enthalpy) !", rhol_et, rhor_et
      print *, rhol, rhor
      print *, lambda_l, lambda_r
      error stop
    end if

    sl = vn_l - lambda_l/rhol
    sr = vn_r + lambda_r/rhor

    sym_flux = 0.5_DOUBLE*(fl + fr) - 0.5_DOUBLE* &
      (abs(sl)*(sol_l_et - sol_l_h) + &
      abs(v_et)*(sol_r_et - sol_l_et) + &
      abs(sr)*(sol_r_h - sol_r_et))

    ! (0, n, 0) and not (0, n, v_et) -- see the header comment.
    nonclassical = 0.5_DOUBLE*(pr_bar - pl_bar)*(/0.0_DOUBLE, n, 0.0_DOUBLE/)

    lr_flux(:, 1) = sym_flux - nonclassical
    lr_flux(:, 2) = -(sym_flux + nonclassical)
  end subroutine multi_point_enthalpy

  subroutine compute_lambdas_and_solve_nodal_velocity(mesh, id_vert, sol_w_lr, lambda, v_bars, v_node, p_bound)
    use ns_global_data_module, only: bc_style, boundary_2d
    use linear_solver_module
    use ns_global_data_module, only: vp_gcorr
    implicit none

    type(mesh_type), intent(in) :: mesh
    integer(kind=ENTIER), intent(in) :: id_vert
    real(kind=DOUBLE), dimension(5, 2, mesh%vert(id_vert)%n_sub_faces_neigh), &
      intent(in) :: sol_w_lr
    real(kind=DOUBLE), dimension(2, mesh%vert(id_vert)%n_sub_faces_neigh), &
      intent(inout) :: lambda
    real(kind=DOUBLE), dimension(mesh%vert(id_vert)%n_sub_faces_neigh), &
      intent(inout) :: v_bars
    real(kind=DOUBLE), dimension(3), intent(inout) :: v_node
    real(kind=DOUBLE), intent(inout) :: p_bound

    integer(kind=ENTIER) :: iter
    integer(kind=ENTIER) :: j, id_sub_face, id_face, le, re
    real(kind=DOUBLE) :: rhol, vn_l, pl, al, lambda_l
    real(kind=DOUBLE) :: rhor, vn_r, pr, ar, lambda_r
    real(kind=DOUBLE) :: v_et
    real(kind=DOUBLE), dimension(3) :: Rp, Bp
    real(kind=DOUBLE), dimension(3,3) :: Gp, matG
    real(kind=DOUBLE), dimension(3) :: Sp, dxc, vg
    real(kind=DOUBLE) :: s_gc, detG
    integer(kind=ENTIER) :: kg, ndg
    real(kind=DOUBLE), dimension(3, 3) :: mat

    Bp = wall_normal(mesh, id_vert)
    v_node = 0.0_DOUBLE
    iter = 0
    do while (iter < 4)
      iter = iter + 1

      mat(:, :) = 0.0_DOUBLE
      Rp(:) = 0.0_DOUBLE
      Gp(:,:) = 0.0_DOUBLE
      Sp(:) = 0.0_DOUBLE

      do j = 1, mesh%vert(id_vert)%n_sub_faces_neigh
        id_sub_face = mesh%vert(id_vert)%sub_face_neigh(j)
        id_face = mesh%sub_face(id_sub_face)%mesh_face

        le = mesh%face(id_face)%left_neigh
        re = mesh%face(id_face)%right_neigh

        rhol = sol_w_lr(1, 1, j)
        vn_l = dot_product(sol_w_lr(2:4, 1, j), mesh%sub_face(id_sub_face)%norm)
        pl = sol_w_lr(5, 1, j)
        al = sound_speed_w(sol_w_lr(:, 1, j))

        rhor = sol_w_lr(1, 2, j)
        vn_r = dot_product(sol_w_lr(2:4, 2, j), mesh%sub_face(id_sub_face)%norm)
        pr = sol_w_lr(5, 2, j)
        ar = sound_speed_w(sol_w_lr(:, 2, j))

        lambda_l = lambda(1, j)
        lambda_r = lambda(2, j)

        if (iter == 1) then
          lambda_l = max(lambda_l, al*rhol, &
            sqrt(rhol*max(0.0_DOUBLE, pr - pl)), &
            -rhol*(vn_r - vn_l))
          lambda_r = max(lambda_r, ar*rhor, &
            sqrt(rhor*max(0.0_DOUBLE, pl - pr)), &
            -rhor*(vn_r - vn_l))

          v_bars(j) = (lambda_l*vn_l + lambda_r*vn_r - (pr - pl)) &
            /(lambda_r + lambda_l)

          lambda_l = max(lambda_l, al*rhol*(1.0_DOUBLE &
            + 1.5_DOUBLE*max(0.0_DOUBLE, -(v_bars(j) - vn_l)/al)))
          lambda_r = max(lambda_r, ar*rhor*(1.0_DOUBLE &
            + 1.5_DOUBLE*max(0.0_DOUBLE, (v_bars(j) - vn_r)/ar)))
        else
          if (is_wall(re) .and. bc_style == 1) then
            lambda_l = max(lambda_l, al*rhol*(1.0_DOUBLE &
              + 1.5_DOUBLE*max(0.0_DOUBLE, -(v_bars(j) - vn_l)/al)))
            lambda_r = max(lambda_r, ar*rhor*(1.0_DOUBLE &
              + 1.5_DOUBLE*max(0.0_DOUBLE, (v_bars(j) - vn_r)/ar)))
          else
            v_et = dot_product(v_node, mesh%sub_face(id_sub_face)%norm)
            lambda_l = max(lambda_l, al*rhol*(1.0_DOUBLE &
              + 1.5_DOUBLE*max(0.0_DOUBLE, -(v_et - vn_l)/al)))
            lambda_r = max(lambda_r, ar*rhor*(1.0_DOUBLE &
              + 1.5_DOUBLE*max(0.0_DOUBLE, (v_et - vn_r)/ar)))
          end if
        end if

        lambda(1, j) = lambda_l
        lambda(2, j) = lambda_r

        v_bars(j) = (lambda_l*vn_l + lambda_r*vn_r - (pr - pl)) &
          /(lambda_r + lambda_l)

        if (is_wall(re)) then
          if (bc_style == 0 .or. bc_style == 2) then
            mat = mat &
              + (lambda_r + lambda_l)*mesh%sub_face(id_sub_face)%area &
              *tensor_product_3(mesh%sub_face(id_sub_face)%norm, &
              mesh%sub_face(id_sub_face)%norm)
            if (bc_style == 0) then
              Rp = Rp + mesh%sub_face(id_sub_face)%area &
                *(lambda_r + lambda_l)*v_bars(j) &
                *mesh%sub_face(id_sub_face)%norm
            else if (bc_style == 2) then
              if (boundary_2d) then
                if (abs(mesh%sub_face(id_sub_face)%norm(3)) < 1e-8_DOUBLE) then
                  Rp = Rp + mesh%sub_face(id_sub_face)%area &
                    *pl*mesh%sub_face(id_sub_face)%norm
                end if
              else
                Rp = Rp + mesh%sub_face(id_sub_face)%area &
                  *pl*mesh%sub_face(id_sub_face)%norm
              end if
            end if
          end if
        else
          mat = mat + (lambda_r + lambda_l)*mesh%sub_face(id_sub_face)%area &
            *tensor_product_3(mesh%sub_face(id_sub_face)%norm, &
            mesh%sub_face(id_sub_face)%norm)
          Rp = Rp + mesh%sub_face(id_sub_face)%area* &
            (lambda_r + lambda_l)*v_bars(j)*mesh%sub_face(id_sub_face)%norm
          if (vp_gcorr) then
            ! Sp : part de PRESSION de Rp.  Gp : tenseur de moments, purement
            ! geometrique (aucun lambda). Voir vp_gcorr dans lagrange_module.
            Sp = Sp + mesh%sub_face(id_sub_face)%area &
              *(sol_w_lr(5, 1, j) - sol_w_lr(5, 2, j))*mesh%sub_face(id_sub_face)%norm
            dxc = mesh%elem(mesh%face(mesh%sub_face(id_sub_face)%mesh_face)%right_neigh)%coord &
                - mesh%elem(mesh%face(mesh%sub_face(id_sub_face)%mesh_face)%left_neigh)%coord
            Gp = Gp + mesh%sub_face(id_sub_face)%area &
              *tensor_product_3(mesh%sub_face(id_sub_face)%norm, dxc)
          end if
        end if
      end do

      if (bc_style == 2) then
        if (maxval(abs(Bp)) > 1e-8_DOUBLE) then
          call pseudo_inverse_inplace_lapack(3, mat)
          p_bound = dot_product(matmul(mat, Rp), Bp)/dot_product(matmul(mat, Bp), Bp)
          v_node = matmul(mat, Rp - p_bound*Bp)
          v_node = v_node - dot_product(v_node, Bp)/dot_product(Bp, Bp)*Bp
        else
          call lu_solve_inplace_lapack(3, mat, v_node, Rp)
        end if
      else
        call pseudo_inverse_inplace_lapack(3, mat)
        v_node = matmul(mat, Rp)
        if (vp_gcorr) then
          ndg = 3
          if (boundary_2d) then
            Gp(3,:) = 0.0_DOUBLE; Gp(:,3) = 0.0_DOUBLE; Gp(3,3) = 1.0_DOUBLE
            ndg = 2
          end if
          detG = Gp(1,1)*(Gp(2,2)*Gp(3,3)-Gp(2,3)*Gp(3,2)) &
               - Gp(1,2)*(Gp(2,1)*Gp(3,3)-Gp(2,3)*Gp(3,1)) &
               + Gp(1,3)*(Gp(2,1)*Gp(3,2)-Gp(2,2)*Gp(3,1))
          if (abs(detG) > 1.0e-30_DOUBLE) then
            matG = matmul(mat, Gp)
            s_gc = 0.0_DOUBLE
            do kg = 1, ndg
              s_gc = s_gc + matG(kg,kg)
            end do
            s_gc = s_gc / real(ndg, DOUBLE)
            call lu_solve_inplace_lapack(3, Gp, vg, Sp)
            v_node = matmul(mat, Rp - Sp) + s_gc*vg
            if (boundary_2d) v_node(3) = 0.0_DOUBLE
          end if
        end if
      end if
    end do
  end subroutine compute_lambdas_and_solve_nodal_velocity

  subroutine compute_lambdas_and_solve_nodal_velocity_iso(mesh, id_vert, sol_w_lr, lambda, v_bars, v_node, p_bound)
    use ns_global_data_module, only: bc_style, boundary_2d
    use linear_solver_module
    implicit none

    type(mesh_type), intent(in) :: mesh
    integer(kind=ENTIER), intent(in) :: id_vert
    real(kind=DOUBLE), dimension(5, 2, mesh%vert(id_vert)%n_sub_faces_neigh), &
      intent(in) :: sol_w_lr
    real(kind=DOUBLE), dimension(2, mesh%vert(id_vert)%n_sub_faces_neigh), &
      intent(inout) :: lambda
    real(kind=DOUBLE), dimension(mesh%vert(id_vert)%n_sub_faces_neigh), &
      intent(inout) :: v_bars
    real(kind=DOUBLE), dimension(3), intent(inout) :: v_node
    real(kind=DOUBLE), intent(inout) :: p_bound

    integer(kind=ENTIER) :: iter
    integer(kind=ENTIER) :: j, id_sub_face, id_face, le, re
    real(kind=DOUBLE) :: rhol, vn_l, pl, al, lambda_l
    real(kind=DOUBLE) :: rhor, vn_r, pr, ar, lambda_r
    real(kind=DOUBLE) :: v_et
    real(kind=DOUBLE), dimension(3) :: Rp, Bp
    real(kind=DOUBLE), dimension(3, 3) :: mat
    real(kind=DOUBLE), dimension(2, mesh%vert(id_vert)%n_sub_faces_neigh) :: a_lr

    Bp = wall_normal(mesh, id_vert)
    v_node = 0.0_DOUBLE
    ! etats fixes pendant les iterations : vitesses du son calculees une fois (cher en gaz reel)
    do j = 1, mesh%vert(id_vert)%n_sub_faces_neigh
      a_lr(1, j) = sound_speed_w(sol_w_lr(:, 1, j))
      a_lr(2, j) = sound_speed_w(sol_w_lr(:, 2, j))
    end do
    iter = 0
    do while (iter < 4)
      iter = iter + 1

      mat(:, :) = 0.0_DOUBLE
      Rp(:) = 0.0_DOUBLE

      do j = 1, mesh%vert(id_vert)%n_sub_faces_neigh
        id_sub_face = mesh%vert(id_vert)%sub_face_neigh(j)
        id_face = mesh%sub_face(id_sub_face)%mesh_face

        le = mesh%face(id_face)%left_neigh
        re = mesh%face(id_face)%right_neigh

        rhol = sol_w_lr(1, 1, j)
        vn_l = dot_product(sol_w_lr(2:4, 1, j), mesh%sub_face(id_sub_face)%norm)
        pl = sol_w_lr(5, 1, j)
        al = a_lr(1, j)

        rhor = sol_w_lr(1, 2, j)
        vn_r = dot_product(sol_w_lr(2:4, 2, j), mesh%sub_face(id_sub_face)%norm)
        pr = sol_w_lr(5, 2, j)
        ar = a_lr(2, j)

        lambda_l = lambda(1, j)
        lambda_r = lambda(2, j)

        if (iter == 1) then
          lambda_l = max(lambda_l, al*rhol, &
            sqrt(rhol*max(0.0_DOUBLE, pr - pl)), &
            -rhol*(vn_r - vn_l))
          lambda_r = max(lambda_r, ar*rhor, &
            sqrt(rhor*max(0.0_DOUBLE, pl - pr)), &
            -rhor*(vn_r - vn_l))

          v_bars(j) = (lambda_l*vn_l + lambda_r*vn_r - (pr - pl)) &
            /(lambda_r + lambda_l)

          lambda_l = max(lambda_l, al*rhol*(1.0_DOUBLE &
            + 1.5_DOUBLE*max(0.0_DOUBLE, -(v_bars(j) - vn_l)/al)))
          lambda_r = max(lambda_r, ar*rhor*(1.0_DOUBLE &
            + 1.5_DOUBLE*max(0.0_DOUBLE, (v_bars(j) - vn_r)/ar)))
        else
          if (is_wall(re) .and. bc_style == 1) then
            lambda_l = max(lambda_l, al*rhol*(1.0_DOUBLE &
              + 1.5_DOUBLE*max(0.0_DOUBLE, -(v_bars(j) - vn_l)/al)))
            lambda_r = max(lambda_r, ar*rhor*(1.0_DOUBLE &
              + 1.5_DOUBLE*max(0.0_DOUBLE, (v_bars(j) - vn_r)/ar)))
          else
            v_et = dot_product(v_node, mesh%sub_face(id_sub_face)%norm)
            lambda_l = max(lambda_l, al*rhol*(1.0_DOUBLE &
              + 1.5_DOUBLE*max(0.0_DOUBLE, -(v_et - vn_l)/al)))
            lambda_r = max(lambda_r, ar*rhor*(1.0_DOUBLE &
              + 1.5_DOUBLE*max(0.0_DOUBLE, (v_et - vn_r)/ar)))
          end if
        end if

        lambda(1, j) = lambda_l
        lambda(2, j) = lambda_r

        v_bars(j) = (lambda_l*vn_l + lambda_r*vn_r - (pr - pl)) &
          /(lambda_r + lambda_l)

        if (is_wall(re)) then
          if (bc_style == 0 .or. bc_style == 2) then
            mat = mat &
              + (lambda_r + lambda_l) &
              *tensor_product_3(mesh%sub_face(id_sub_face)%norm, &
              mesh%sub_face(id_sub_face)%norm)
            if (bc_style == 0) then
              Rp = Rp + (lambda_r + lambda_l)*v_bars(j) &
                *mesh%sub_face(id_sub_face)%norm
            else if (bc_style == 2) then
              if (boundary_2d) then
                if (abs(mesh%sub_face(id_sub_face)%norm(3)) < 1e-8_DOUBLE) then
                  Rp = Rp + pl*mesh%sub_face(id_sub_face)%norm
                end if
              else
                Rp = Rp + pl*mesh%sub_face(id_sub_face)%norm
              end if
            end if
          end if
        else
          mat = mat + (lambda_r + lambda_l) &
            *tensor_product_3(mesh%sub_face(id_sub_face)%norm, mesh%sub_face(id_sub_face)%norm)
          Rp = Rp + (lambda_r + lambda_l)*v_bars(j)*mesh%sub_face(id_sub_face)%norm
        end if
      end do

      if (bc_style == 2) then
        if (maxval(abs(Bp)) > 1e-8_DOUBLE) then
          call pseudo_inverse_inplace_lapack(3, mat)
          p_bound = dot_product(matmul(mat, Rp), Bp)/dot_product(matmul(mat, Bp), Bp)
          v_node = matmul(mat, Rp - p_bound*Bp)
          v_node = v_node - dot_product(v_node, Bp)/dot_product(Bp, Bp)*Bp
        else
          call lu_solve_inplace_lapack(3, mat, v_node, Rp)
        end if
      else
        call pseudo_inverse_inplace_lapack(3, mat)
        v_node = matmul(mat, Rp)
      end if
    end do
  end subroutine compute_lambdas_and_solve_nodal_velocity_iso

  ! Velocity part of the nodal solve of multi_point_iso with the final lambdas: the same system with
  ! the pressures removed, sum (lam_l + lam_r) (u.n) n = sum (lam_l vn_l + lam_r vn_r) n.
  subroutine nodal_velocity_part_iso(mesh, id_vert, sol_w_lr, lambda, u_bar)
    use ns_global_data_module, only: bc_style
    use linear_solver_module
    implicit none
    type(mesh_type), intent(in) :: mesh
    integer(kind=ENTIER), intent(in) :: id_vert
    real(kind=DOUBLE), dimension(5, 2, mesh%vert(id_vert)%n_sub_faces_neigh), intent(in) :: sol_w_lr
    real(kind=DOUBLE), dimension(2, mesh%vert(id_vert)%n_sub_faces_neigh), intent(in) :: lambda
    real(kind=DOUBLE), dimension(3), intent(out) :: u_bar
    integer(kind=ENTIER) :: j, id_sub_face, re
    real(kind=DOUBLE) :: vn_l, vn_r, pb
    real(kind=DOUBLE), dimension(3) :: Rp, Bp, n
    real(kind=DOUBLE), dimension(3, 3) :: mat

    Bp = wall_normal(mesh, id_vert)
    mat = 0.0_DOUBLE
    Rp = 0.0_DOUBLE
    do j = 1, mesh%vert(id_vert)%n_sub_faces_neigh
      id_sub_face = mesh%vert(id_vert)%sub_face_neigh(j)
      re = mesh%face(mesh%sub_face(id_sub_face)%mesh_face)%right_neigh
      n = mesh%sub_face(id_sub_face)%norm
      vn_l = dot_product(sol_w_lr(2:4, 1, j), n)
      vn_r = dot_product(sol_w_lr(2:4, 2, j), n)
      if (is_wall(re)) then
        if (bc_style == 0 .or. bc_style == 2) mat = mat + (lambda(1, j) + lambda(2, j))*tensor_product_3(n, n)
        if (bc_style == 0) Rp = Rp + (lambda(1, j)*vn_l + lambda(2, j)*vn_r)*n
      else
        mat = mat + (lambda(1, j) + lambda(2, j))*tensor_product_3(n, n)
        Rp = Rp + (lambda(1, j)*vn_l + lambda(2, j)*vn_r)*n
      end if
    end do
    if (bc_style == 2) then
      if (maxval(abs(Bp)) > 1e-8_DOUBLE) then
        call pseudo_inverse_inplace_lapack(3, mat)
        pb = dot_product(matmul(mat, Rp), Bp)/dot_product(matmul(mat, Bp), Bp)
        u_bar = matmul(mat, Rp - pb*Bp)
        u_bar = u_bar - dot_product(u_bar, Bp)/dot_product(Bp, Bp)*Bp
      else
        call lu_solve_inplace_lapack(3, mat, u_bar, Rp)
      end if
    else
      call pseudo_inverse_inplace_lapack(3, mat)
      u_bar = matmul(mat, Rp)
    end if
  end subroutine nodal_velocity_part_iso

  subroutine multi_point_pressure(sol_w_l, sol_w_r, n, lr_flux, p_nodal, &
      lambda_l, lambda_r, sl, sr)
    implicit none

    real(kind=DOUBLE), intent(in) :: p_nodal
    real(kind=DOUBLE), dimension(5), intent(in) :: sol_w_l, sol_w_r
    real(kind=DOUBLE), dimension(3), intent(in) :: n
    real(kind=DOUBLE), dimension(5) :: sol_l, sol_r
    real(kind=DOUBLE), intent(inout) :: lambda_l, lambda_r
    real(kind=DOUBLE), dimension(5, 2), intent(inout) :: lr_flux
    real(kind=DOUBLE), intent(inout) :: sl, sr

    real(kind=DOUBLE) :: rhol, rhor, vn_l, vn_r, pl, pr, el, er
    real(kind=DOUBLE) :: vn_bar, vn_l_et, vn_r_et, rhol_et, rhor_et
    real(kind=DOUBLE), dimension(3) :: vt_l, vt_r
    real(kind=DOUBLE), dimension(5) :: fl, fr, sol_l_et, sol_r_et

    rhol  = sol_w_l(1)
    vn_l  = dot_product(sol_w_l(2:4), n)
    pl    = sol_w_l(5)
    vt_l  = sol_w_l(2:4) - vn_l*n
    sol_l = primit_to_conserv(sol_w_l)
    el    = sol_l(5)/rhol

    rhor  = sol_w_r(1)
    vn_r  = dot_product(sol_w_r(2:4), n)
    pr    = sol_w_r(5)
    vt_r  = sol_w_r(2:4) - vn_r*n
    sol_r = primit_to_conserv(sol_w_r)
    er    = sol_r(5)/rhor

    fl(1)   = vn_l*sol_l(1)
    fl(2:4) = vn_l*sol_l(2:4) + pl*n
    fl(5)   = (sol_l(5) + pl)*vn_l

    fr(1)   = vn_r*sol_r(1)
    fr(2:4) = vn_r*sol_r(2:4) + pr*n
    fr(5)   = (sol_r(5) + pr)*vn_r

    vn_bar = (lambda_l*vn_l + lambda_r*vn_r - (pr - pl))/(lambda_r + lambda_l)

    vn_l_et  = vn_l - (p_nodal - pl)/lambda_l
    rhol_et  = 1.0_DOUBLE/(1.0_DOUBLE/rhol + (vn_bar - vn_l)/lambda_l)
    sol_l_et(1)   = rhol_et
    sol_l_et(2:4) = rhol_et*(vt_l + vn_l_et*n)
    sol_l_et(5)   = rhol_et*(el + (pl*vn_l - p_nodal*vn_bar)/lambda_l)

    vn_r_et  = vn_r + (p_nodal - pr)/lambda_r
    rhor_et  = 1.0_DOUBLE/(1.0_DOUBLE/rhor + (vn_r - vn_bar)/lambda_r)
    sol_r_et(1)   = rhor_et
    sol_r_et(2:4) = rhor_et*(vt_r + vn_r_et*n)
    sol_r_et(5)   = rhor_et*(er + (p_nodal*vn_bar - pr*vn_r)/lambda_r)

    sl = vn_l - lambda_l/rhol
    sr = vn_r + lambda_r/rhor

    ! diagnostic only: star internal energies, computed and in closed form
    mpp_diag(3) = el - 0.5_DOUBLE*dot_product(sol_w_l(2:4), sol_w_l(2:4))
    mpp_diag(1) = (sol_l_et(5) - 0.5_DOUBLE*dot_product(sol_l_et(2:4), sol_l_et(2:4))/rhol_et)/rhol_et
    mpp_diag(2) = mpp_diag(3) - p_nodal*(vn_bar - vn_l)/lambda_l - 0.5_DOUBLE*((pl - p_nodal)/lambda_l)**2
    mpp_diag(6) = er - 0.5_DOUBLE*dot_product(sol_w_r(2:4), sol_w_r(2:4))
    mpp_diag(4) = (sol_r_et(5) - 0.5_DOUBLE*dot_product(sol_r_et(2:4), sol_r_et(2:4))/rhor_et)/rhor_et
    mpp_diag(5) = mpp_diag(6) + p_nodal*(vn_bar - vn_r)/lambda_r - 0.5_DOUBLE*((p_nodal - pr)/lambda_r)**2
    mpp_diag(7) = -p_nodal*(vn_bar - vn_l)/lambda_l
    mpp_diag(8) = -0.5_DOUBLE*((pl - p_nodal)/lambda_l)**2
    mpp_diag(9) = p_nodal*(vn_bar - vn_r)/lambda_r
    mpp_diag(10) = -0.5_DOUBLE*((p_nodal - pr)/lambda_r)**2

    lr_flux(:, 1) = 0.5_DOUBLE*(fl + fr) - 0.5_DOUBLE* &
      (abs(sl)*(sol_l_et - sol_l) + &
      abs(vn_bar)*(sol_r_et - sol_l_et) + &
      abs(sr)*(sol_r - sol_r_et))
    lr_flux(:, 2) = -lr_flux(:, 1)
  end subroutine multi_point_pressure

  subroutine multi_point_pressure_ph(sol_w_l, sol_w_r, n, lr_flux, p_nodal, &
      lambda_l, lambda_r, sl, sr)
    implicit none

    real(kind=DOUBLE), intent(in) :: p_nodal
    real(kind=DOUBLE), dimension(5), intent(in) :: sol_w_l, sol_w_r
    real(kind=DOUBLE), dimension(3), intent(in) :: n
    real(kind=DOUBLE), dimension(5) :: sol_l, sol_r
    real(kind=DOUBLE), intent(inout) :: lambda_l, lambda_r
    real(kind=DOUBLE), dimension(5, 2), intent(inout) :: lr_flux
    real(kind=DOUBLE), intent(inout) :: sl, sr

    real(kind=DOUBLE) :: rhol, rhor, vn_l, vn_r, pl, pr, el, er
    real(kind=DOUBLE) :: vn_bar, vn_l_et, vn_r_et, rhol_et, rhor_et
    real(kind=DOUBLE), dimension(3) :: vt_l, vt_r
    real(kind=DOUBLE), dimension(5) :: fl, fr, sol_l_et, sol_r_et

    rhol  = sol_w_l(1)
    vn_l  = dot_product(sol_w_l(2:4), n)
    pl    = sol_w_l(5)
    vt_l  = sol_w_l(2:4) - vn_l*n
    sol_l = primit_to_conserv(sol_w_l)
    el    = sol_l(5)/rhol

    rhor  = sol_w_r(1)
    vn_r  = dot_product(sol_w_r(2:4), n)
    pr    = sol_w_r(5)
    vt_r  = sol_w_r(2:4) - vn_r*n
    sol_r = primit_to_conserv(sol_w_r)
    er    = sol_r(5)/rhor

    fl(1)   = vn_l*sol_l(1)
    fl(2:4) = vn_l*sol_l(2:4) + pl*n
    fl(5)   = (sol_l(5) + pl)*vn_l

    fr(1)   = vn_r*sol_r(1)
    fr(2:4) = vn_r*sol_r(2:4) + pr*n
    fr(5)   = (sol_r(5) + pr)*vn_r

    vn_bar = (lambda_l*vn_l + lambda_r*vn_r - (pr - pl))/(lambda_r + lambda_l)

    vn_l_et  = vn_l - (p_nodal - pl)/lambda_l
    rhol_et  = 1.0_DOUBLE/(1.0_DOUBLE/rhol + (vn_bar - vn_l)/lambda_l)
    sol_l_et(1)   = rhol_et
    sol_l_et(2:4) = rhol_et*(vt_l + vn_l_et*n)
    sol_l_et(5)   = rhol_et*(el + (pl*vn_l - p_nodal*vn_l_et)/lambda_l)

    vn_r_et  = vn_r + (p_nodal - pr)/lambda_r
    rhor_et  = 1.0_DOUBLE/(1.0_DOUBLE/rhor + (vn_r - vn_bar)/lambda_r)
    sol_r_et(1)   = rhor_et
    sol_r_et(2:4) = rhor_et*(vt_r + vn_r_et*n)
    sol_r_et(5)   = rhor_et*(er + (p_nodal*vn_r_et - pr*vn_r)/lambda_r)

    sl = vn_l - lambda_l/rhol
    sr = vn_r + lambda_r/rhor

    lr_flux(:, 1) = 0.5_DOUBLE*(fl + fr) - 0.5_DOUBLE* &
      (abs(sl)*(sol_l_et - sol_l) + &
      abs(vn_bar)*(sol_r_et - sol_l_et) + &
      abs(sr)*(sol_r - sol_r_et))
    lr_flux(:, 2) = -lr_flux(:, 1)
  end subroutine multi_point_pressure_ph

  subroutine compute_lambdas_and_solve_nodal_pressure(mesh, id_vert, sol_w_lr, lambda, p_bars, p_node)
    use ns_global_data_module, only: bc_style
    implicit none

    type(mesh_type), intent(in) :: mesh
    integer(kind=ENTIER), intent(in) :: id_vert
    real(kind=DOUBLE), dimension(5, 2, mesh%vert(id_vert)%n_sub_faces_neigh), &
      intent(in) :: sol_w_lr
    real(kind=DOUBLE), dimension(2, mesh%vert(id_vert)%n_sub_faces_neigh), &
      intent(inout) :: lambda
    real(kind=DOUBLE), dimension(mesh%vert(id_vert)%n_sub_faces_neigh), &
      intent(inout) :: p_bars
    real(kind=DOUBLE), intent(inout) :: p_node

    integer(kind=ENTIER) :: j, id_sub_face, le, re, iter, n_iter
    real(kind=DOUBLE) :: rhol, vn_l, pl, al, lambda_l
    real(kind=DOUBLE) :: rhor, vn_r, pr, ar, lambda_r
    real(kind=DOUBLE) :: s1, s2, p_prev

    ! Fixed-point iteration on (lambda, p_node). The lambdas only ever grow (they
    ! are updated through max()), so the iteration is monotone and converges; the
    ! former hard stop at 10 sweeps was however not always enough in a strong
    ! shock (Mach 27 half-cylinder on triangles), leaving the lambdas too small
    ! for the intermediate states to stay positive -- the run then died on
    ! "BAD OMEGA". Iterate to convergence instead, with a generous cap: where 10
    ! sweeps already sufficed the same fixed point is reached, so results there
    ! are unchanged.
    n_iter = 100
    p_node = 0.0_DOUBLE
    p_prev = 0.0_DOUBLE
    do iter = 1, n_iter
      s1 = 0.0_DOUBLE
      s2 = 0.0_DOUBLE

      do j = 1, mesh%vert(id_vert)%n_sub_faces_neigh
        id_sub_face = mesh%vert(id_vert)%sub_face_neigh(j)
        le = mesh%face(mesh%sub_face(id_sub_face)%mesh_face)%left_neigh
        re = mesh%face(mesh%sub_face(id_sub_face)%mesh_face)%right_neigh

        rhol    = sol_w_lr(1, 1, j)
        vn_l    = dot_product(sol_w_lr(2:4, 1, j), mesh%sub_face(id_sub_face)%norm)
        pl      = sol_w_lr(5, 1, j)
        al      = sound_speed_w(sol_w_lr(:, 1, j))

        rhor    = sol_w_lr(1, 2, j)
        vn_r    = dot_product(sol_w_lr(2:4, 2, j), mesh%sub_face(id_sub_face)%norm)
        pr      = sol_w_lr(5, 2, j)
        ar      = sound_speed_w(sol_w_lr(:, 2, j))

        lambda_l = lambda(1, j)
        lambda_r = lambda(2, j)

        if (iter == 1) then
          lambda_l = max(lambda_l, al*rhol, sqrt(rhol*max(0.0_DOUBLE, pr - pl)), -rhol*(vn_r - vn_l))
          lambda_r = max(lambda_r, ar*rhor, sqrt(rhor*max(0.0_DOUBLE, pl - pr)), -rhor*(vn_r - vn_l))

          p_bars(j) = (lambda_r*pl + lambda_l*pr - lambda_r*lambda_l*(vn_r - vn_l))/(lambda_r + lambda_l)
          lambda_l = max(lambda_l, al*rhol + 1.5_DOUBLE*sqrt(max(0.0_DOUBLE, (p_bars(j) - pl)*rhol)))
          lambda_r = max(lambda_r, ar*rhor + 1.5_DOUBLE*sqrt(max(0.0_DOUBLE, (p_bars(j) - pr)*rhor)))
        else
          if (bc_style == 1 .and. is_wall(re)) then
            lambda_l = max(lambda_l, al*rhol + 1.5_DOUBLE*sqrt(max(0.0_DOUBLE, (p_bars(j) - pl)*rhol)))
            lambda_r = max(lambda_r, ar*rhor + 1.5_DOUBLE*sqrt(max(0.0_DOUBLE, (p_bars(j) - pr)*rhor)))
          else
            lambda_l = max(lambda_l, al*rhol + 1.5_DOUBLE*sqrt(max(0.0_DOUBLE, (p_node - pl)*rhol)))
            lambda_r = max(lambda_r, ar*rhor + 1.5_DOUBLE*sqrt(max(0.0_DOUBLE, (p_node - pr)*rhor)))
          end if
        end if

        p_bars(j) = (lambda_r*pl + lambda_l*pr - lambda_r*lambda_l*(vn_r - vn_l))/(lambda_r + lambda_l)

        if (bc_style == 1 .and. is_wall(re)) then
          s1 = s1 + (1.0_DOUBLE/lambda_r + 1.0_DOUBLE/lambda_l)*mesh%sub_face(id_sub_face)%area &
            *(lambda_r*pl + lambda_r*lambda_l*vn_l)/(lambda_r + lambda_l)
          s2 = s2 + (1.0_DOUBLE/lambda_l)*mesh%sub_face(id_sub_face)%area
        else
          s1 = s1 + (1.0_DOUBLE/lambda_r + 1.0_DOUBLE/lambda_l)*mesh%sub_face(id_sub_face)%area*p_bars(j)
          s2 = s2 + (1.0_DOUBLE/lambda_r + 1.0_DOUBLE/lambda_l)*mesh%sub_face(id_sub_face)%area
        end if

        lambda(1, j) = lambda_l
        lambda(2, j) = lambda_r
      end do

      p_node = s1/s2

      if (iter > 1) then
        if (abs(p_node - p_prev) <= 1.0e-12_DOUBLE*max(abs(p_node), tiny(1.0_DOUBLE))) exit
      end if
      p_prev = p_node
    end do
  end subroutine compute_lambdas_and_solve_nodal_pressure

  ! Split Lagrangian wave speed lam = rho a + rho Gamma Delta_f, Delta_f = max(0, u_l - u_r):
  ! p_p = sum A c_f pt_f(lam_ac) / sum A c_f, c_f = 1/lam_l + 1/lam_r, delta_f = pt_f(lam) - pt_f(lam_ac).
  subroutine nodal_pressure_split_lambda(mesh, id_vert, sol_w_lr, lambda, delta, p_node)
    use ns_global_data_module, only: gamma
    implicit none

    type(mesh_type), intent(in) :: mesh
    integer(kind=ENTIER), intent(in) :: id_vert
    real(kind=DOUBLE), dimension(5, 2, mesh%vert(id_vert)%n_sub_faces_neigh), &
      intent(in) :: sol_w_lr
    real(kind=DOUBLE), dimension(2, mesh%vert(id_vert)%n_sub_faces_neigh), &
      intent(inout) :: lambda
    real(kind=DOUBLE), dimension(mesh%vert(id_vert)%n_sub_faces_neigh), &
      intent(inout) :: delta
    real(kind=DOUBLE), intent(inout) :: p_node

    integer(kind=ENTIER) :: j, id_sub_face
    real(kind=DOUBLE) :: rhol, vn_l, pl, rhor, vn_r, pr, lac_l, lac_r, lam_l, lam_r
    real(kind=DOUBLE) :: dlt, pt_ac, pt_full, c_f, s1, s2, gam_sh

    gam_sh = 0.5_DOUBLE*(gamma + 1.0_DOUBLE)
    s1 = 0.0_DOUBLE
    s2 = 0.0_DOUBLE
    do j = 1, mesh%vert(id_vert)%n_sub_faces_neigh
      id_sub_face = mesh%vert(id_vert)%sub_face_neigh(j)
      rhol = sol_w_lr(1, 1, j)
      vn_l = dot_product(sol_w_lr(2:4, 1, j), mesh%sub_face(id_sub_face)%norm)
      pl   = sol_w_lr(5, 1, j)
      rhor = sol_w_lr(1, 2, j)
      vn_r = dot_product(sol_w_lr(2:4, 2, j), mesh%sub_face(id_sub_face)%norm)
      pr   = sol_w_lr(5, 2, j)

      dlt   = max(0.0_DOUBLE, vn_l - vn_r)
      lac_l = rhol*sound_speed_w(sol_w_lr(:, 1, j))
      lac_r = rhor*sound_speed_w(sol_w_lr(:, 2, j))
      lam_l = lac_l + rhol*gam_sh*dlt
      lam_r = lac_r + rhor*gam_sh*dlt

      pt_ac   = (lac_r*pl + lac_l*pr - lac_l*lac_r*(vn_r - vn_l))/(lac_l + lac_r)
      pt_full = (lam_r*pl + lam_l*pr - lam_l*lam_r*(vn_r - vn_l))/(lam_l + lam_r)
      c_f     = 1.0_DOUBLE/lam_l + 1.0_DOUBLE/lam_r

      delta(j) = pt_full - pt_ac
      lambda(1, j) = lam_l
      lambda(2, j) = lam_r
      s1 = s1 + mesh%sub_face(id_sub_face)%area*c_f*pt_ac
      s2 = s2 + mesh%sub_face(id_sub_face)%area*c_f
    end do
    p_node = s1/s2
  end subroutine nodal_pressure_split_lambda

  ! Face closure p*_f = pbar_f(lac) + delta_f + delta_p: q_f = pbar_f(lac) + delta_f per sub-face,
  ! delta_p = -sum_f W_f Z_f(lac) [u]_f = p_p - <p>_p, W_f = A_f c_f / sum A c (full lam).
  subroutine nodal_pressure_face_split(mesh, id_vert, sol_w_lr, lambda, q_f, delta_p)
    use ns_global_data_module, only: gamma
    implicit none

    type(mesh_type), intent(in) :: mesh
    integer(kind=ENTIER), intent(in) :: id_vert
    real(kind=DOUBLE), dimension(5, 2, mesh%vert(id_vert)%n_sub_faces_neigh), &
      intent(in) :: sol_w_lr
    real(kind=DOUBLE), dimension(2, mesh%vert(id_vert)%n_sub_faces_neigh), &
      intent(inout) :: lambda
    real(kind=DOUBLE), dimension(mesh%vert(id_vert)%n_sub_faces_neigh), &
      intent(inout) :: q_f
    real(kind=DOUBLE), intent(inout) :: delta_p

    integer(kind=ENTIER) :: j, id_sub_face
    real(kind=DOUBLE) :: rhol, vn_l, pl, rhor, vn_r, pr, lac_l, lac_r, lam_l, lam_r
    real(kind=DOUBLE) :: dlt, pbar_ac, z_ac, pt_full, c_f, s1, s2, gam_sh

    gam_sh = 0.5_DOUBLE*(gamma + 1.0_DOUBLE)
    s1 = 0.0_DOUBLE
    s2 = 0.0_DOUBLE
    do j = 1, mesh%vert(id_vert)%n_sub_faces_neigh
      id_sub_face = mesh%vert(id_vert)%sub_face_neigh(j)
      rhol = sol_w_lr(1, 1, j)
      vn_l = dot_product(sol_w_lr(2:4, 1, j), mesh%sub_face(id_sub_face)%norm)
      pl   = sol_w_lr(5, 1, j)
      rhor = sol_w_lr(1, 2, j)
      vn_r = dot_product(sol_w_lr(2:4, 2, j), mesh%sub_face(id_sub_face)%norm)
      pr   = sol_w_lr(5, 2, j)

      dlt   = max(0.0_DOUBLE, vn_l - vn_r)
      lac_l = rhol*sound_speed_w(sol_w_lr(:, 1, j))
      lac_r = rhor*sound_speed_w(sol_w_lr(:, 2, j))
      lam_l = lac_l + rhol*gam_sh*dlt
      lam_r = lac_r + rhor*gam_sh*dlt

      pbar_ac = (lac_r*pl + lac_l*pr)/(lac_l + lac_r)
      z_ac    = lac_l*lac_r/(lac_l + lac_r)
      pt_full = (lam_r*pl + lam_l*pr - lam_l*lam_r*(vn_r - vn_l))/(lam_l + lam_r)
      c_f     = 1.0_DOUBLE/lam_l + 1.0_DOUBLE/lam_r

      ! q_f = pbar_f(lac) + delta_f, delta_f = pt(lam) - pt(lac)
      q_f(j) = pt_full + z_ac*(vn_r - vn_l)
      lambda(1, j) = lam_l
      lambda(2, j) = lam_r
      s1 = s1 - mesh%sub_face(id_sub_face)%area*c_f*z_ac*(vn_r - vn_l)
      s2 = s2 + mesh%sub_face(id_sub_face)%area*c_f
    end do
    delta_p = s1/s2
  end subroutine nodal_pressure_face_split

  ! Star states of multi_point_pressure_ph with p*_f = p_p + delta_f; energy flux
  ! F_s = p_p u*_s + delta_f u^c, u^c = (lam_l u*_l + lam_r u*_r)/(lam_l + lam_r) = vn_bar.
  subroutine multi_point_pressure_sh(sol_w_l, sol_w_r, n, lr_flux, p_nodal, delta, &
      lambda_l, lambda_r, sl, sr)
    implicit none

    real(kind=DOUBLE), intent(in) :: p_nodal, delta
    real(kind=DOUBLE), dimension(5), intent(in) :: sol_w_l, sol_w_r
    real(kind=DOUBLE), dimension(3), intent(in) :: n
    real(kind=DOUBLE), dimension(5) :: sol_l, sol_r
    real(kind=DOUBLE), intent(inout) :: lambda_l, lambda_r
    real(kind=DOUBLE), dimension(5, 2), intent(inout) :: lr_flux
    real(kind=DOUBLE), intent(inout) :: sl, sr

    real(kind=DOUBLE) :: rhol, rhor, vn_l, vn_r, pl, pr, el, er, pst, fe_l, fe_r
    real(kind=DOUBLE) :: vn_bar, vn_l_et, vn_r_et, rhol_et, rhor_et
    real(kind=DOUBLE), dimension(3) :: vt_l, vt_r
    real(kind=DOUBLE), dimension(5) :: fl, fr, sol_l_et, sol_r_et

    rhol  = sol_w_l(1)
    vn_l  = dot_product(sol_w_l(2:4), n)
    pl    = sol_w_l(5)
    vt_l  = sol_w_l(2:4) - vn_l*n
    sol_l = primit_to_conserv(sol_w_l)
    el    = sol_l(5)/rhol

    rhor  = sol_w_r(1)
    vn_r  = dot_product(sol_w_r(2:4), n)
    pr    = sol_w_r(5)
    vt_r  = sol_w_r(2:4) - vn_r*n
    sol_r = primit_to_conserv(sol_w_r)
    er    = sol_r(5)/rhor

    fl(1)   = vn_l*sol_l(1)
    fl(2:4) = vn_l*sol_l(2:4) + pl*n
    fl(5)   = (sol_l(5) + pl)*vn_l

    fr(1)   = vn_r*sol_r(1)
    fr(2:4) = vn_r*sol_r(2:4) + pr*n
    fr(5)   = (sol_r(5) + pr)*vn_r

    pst    = p_nodal + delta
    vn_bar = (lambda_l*vn_l + lambda_r*vn_r - (pr - pl))/(lambda_r + lambda_l)

    vn_l_et = vn_l - (pst - pl)/lambda_l
    vn_r_et = vn_r + (pst - pr)/lambda_r
    fe_l = p_nodal*vn_l_et + delta*vn_bar
    fe_r = p_nodal*vn_r_et + delta*vn_bar

    rhol_et  = 1.0_DOUBLE/(1.0_DOUBLE/rhol + (vn_bar - vn_l)/lambda_l)
    sol_l_et(1)   = rhol_et
    sol_l_et(2:4) = rhol_et*(vt_l + vn_l_et*n)
    sol_l_et(5)   = rhol_et*(el + (pl*vn_l - fe_l)/lambda_l)

    rhor_et  = 1.0_DOUBLE/(1.0_DOUBLE/rhor + (vn_r - vn_bar)/lambda_r)
    sol_r_et(1)   = rhor_et
    sol_r_et(2:4) = rhor_et*(vt_r + vn_r_et*n)
    sol_r_et(5)   = rhor_et*(er + (fe_r - pr*vn_r)/lambda_r)

    sl = vn_l - lambda_l/rhol
    sr = vn_r + lambda_r/rhor

    lr_flux(:, 1) = 0.5_DOUBLE*(fl + fr) - 0.5_DOUBLE* &
      (abs(sl)*(sol_l_et - sol_l) + &
      abs(vn_bar)*(sol_r_et - sol_l_et) + &
      abs(sr)*(sol_r - sol_r_et))
    lr_flux(:, 2) = -lr_flux(:, 1)
  end subroutine multi_point_pressure_sh

  subroutine compute_lambdas_and_solve_nodal_velocity_new(ng, weight, norm, &
      lambda_l, lambda_r, sol_w_l, sol_w_r, v_node)
    use ns_global_data_module, only: bc_style, boundary_2d
    use linear_solver_module
    implicit none

    integer(kind=ENTIER), intent(in) :: ng
    real(kind=DOUBLE), dimension(ng), intent(in) :: weight
    real(kind=DOUBLE), dimension(ng), intent(inout) :: lambda_l, lambda_r
    real(kind=DOUBLE), dimension(5, ng), intent(in) :: sol_w_l, sol_w_r
    real(kind=DOUBLE), dimension(3, ng), intent(in) :: norm
    real(kind=DOUBLE), dimension(3), intent(inout) :: v_node

    integer(kind=ENTIER) :: iter, j
    real(kind=DOUBLE) :: rhol, vn_l, pl, al
    real(kind=DOUBLE) :: rhor, vn_r, pr, ar
    real(kind=DOUBLE) :: v_bar, vn_star
    real(kind=DOUBLE), dimension(3) :: rhs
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

      mat = mat + weight(j)*(lambda_r(j)+lambda_l(j))&
        *tensor_product_3(norm(:, j), norm(:, j))
      rhs = rhs + weight(j)*(lambda_r(j)+lambda_l(j))&
        *v_bar*norm(:, j)
    end do
    call pseudo_inverse_inplace_lapack(3, mat)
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

        vn_star = dot_product(v_node, norm(:, j))

        lambda_l(j) = max(lambda_l(j), al*rhol*(1.0_DOUBLE &
          + 1.5_DOUBLE*max(0.0_DOUBLE, -(vn_star - vn_l)/al)))
        lambda_r(j) = max(lambda_r(j), ar*rhor*(1.0_DOUBLE &
          + 1.5_DOUBLE*max(0.0_DOUBLE, (vn_star - vn_r)/ar)))
        v_bar = (lambda_l(j)*vn_l + lambda_r(j)*vn_r - (pr - pl)) &
          /(lambda_r(j) + lambda_l(j))

        mat = mat + weight(j)*(lambda_r(j)+lambda_l(j))&
          *tensor_product_3(norm(:, j), norm(:, j))
        rhs = rhs + weight(j)*(lambda_r(j)+lambda_l(j))&
          *v_bar*norm(:, j)
      end do
      call pseudo_inverse_inplace_lapack(3, mat)
      v_node = matmul(mat, rhs)

    end do
  end subroutine compute_lambdas_and_solve_nodal_velocity_new

  subroutine compute_lambdas_and_solve_nodal_velocity_xq(ng, weight, norm, &
      lambda_l, lambda_r, sol_w_l, sol_w_r, v_node, gradv_node, hessv_node, xq, xp)
    use ns_global_data_module, only: bc_style, boundary_2d
    use linear_solver_module
    implicit none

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
    call pseudo_inverse_inplace_lapack(3, mat)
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

        mat = mat + weight(j)*(lambda_r(j)+lambda_l(j))&
          *tensor_product_3(norm(:, j), norm(:, j))
        v_bar_xq = v_bar - dot_product(norm(:, j), gradv_dx)
        rhs = rhs + weight(j)*(lambda_r(j)+lambda_l(j))&
          *v_bar_xq*norm(:, j)
      end do
      call pseudo_inverse_inplace_lapack(3, mat)
      v_node = matmul(mat, rhs)

    end do
  end subroutine compute_lambdas_and_solve_nodal_velocity_xq

  !Solver for the new scheme nodal energy
  subroutine compute_lambdas_and_solve_nodal_ener_xq(ng, weight, norm, &
      lambda_l, lambda_r, sol_w_l, sol_w_r, e_node, grade_node, hesse_node, xq, xp)
    use ns_global_data_module, only: bc_style, boundary_2d
    use linear_solver_module
    implicit none

    integer(kind=ENTIER), intent(in) :: ng
    real(kind=DOUBLE), dimension(ng), intent(in) :: weight
    real(kind=DOUBLE), dimension(ng), intent(in) :: lambda_l, lambda_r
    real(kind=DOUBLE), dimension(5, ng), intent(in) :: sol_w_l, sol_w_r
    real(kind=DOUBLE), dimension(3, ng), intent(in) :: norm
    real(kind=DOUBLE), dimension(3), intent(in) :: grade_node
    real(kind=DOUBLE), dimension(3,3), intent(in) :: hesse_node
    real(kind=DOUBLE), intent(inout) :: e_node
    real(kind=DOUBLE), dimension(3, ng), intent(in) :: xq
    real(kind=DOUBLE), dimension(3), intent(in) :: xp

    integer(kind=ENTIER) :: iter, j
    real(kind=DOUBLE) :: rhol, vn_l, pl, al, el
    real(kind=DOUBLE) :: rhor, vn_r, pr, ar, er
    real(kind=DOUBLE) :: v_bar, vn_star, e_bar
    real(kind=DOUBLE) :: denom
    real(kind=DOUBLE), dimension(5) :: sol_l, sol_r


    e_node = 0.0_DOUBLE
    denom = 0.0_DOUBLE
    do j=1, ng
      rhol = sol_w_l(1, j)
      vn_l = dot_product(sol_w_l(2:4, j), norm(:, j))
      pl = sol_w_l(5, j)
      al = sound_speed_w(sol_w_l(:, j))
      sol_l = primit_to_conserv(sol_w_l(:, j))
      el = sol_l(5)/sol_l(1)

      rhor = sol_w_r(1, j)
      vn_r = dot_product(sol_w_r(2:4, j), norm(:, j))
      pr = sol_w_r(5, j)
      ar = sound_speed_w(sol_w_r(:, j))
      sol_r = primit_to_conserv(sol_w_r(:, j))
      er = sol_r(5)/sol_r(1)

      e_bar = (lambda_l(j)*el + lambda_r(j)*er - (pr*vn_r - pl*vn_l))&
        /(lambda_r(j) + lambda_l(j))
      block
        integer(kind=ENTIER) :: k, m
        real(kind=DOUBLE), dimension(3) :: dx
        dx = xq(:, j) - xp
        e_bar = e_bar - dot_product(grade_node, dx)
        do k = 1, 3
          do m = 1, 3
            e_bar = e_bar - 0.5_DOUBLE*hesse_node(k, m)*dx(k)*dx(m)
          end do
        end do
      end block
      e_node = e_node + weight(j)*(lambda_r(j)+lambda_l(j))*e_bar
      denom = denom + weight(j)*(lambda_r(j)+lambda_l(j))
    end do
    e_node = e_node / denom
  end subroutine compute_lambdas_and_solve_nodal_ener_xq

  ! ---------------------------------------------------------------------------
  ! VILAR degenerate case: single nodal intermediate state U_p^*
  ! U_p^* = sum_pf A_pf*(sr*U_r - sl*U_l + fl - fr) / sum_pf A_pf*(sr - sl)
  ! ---------------------------------------------------------------------------
  subroutine compute_nodal_state_VILAR(mesh, id_vert, sol_w_lr, sol_p)
    use ns_global_data_module
    implicit none
    type(mesh_type), intent(in) :: mesh
    integer(kind=ENTIER), intent(in) :: id_vert
    real(kind=DOUBLE), dimension(5, 2, *), intent(in) :: sol_w_lr
    real(kind=DOUBLE), dimension(5), intent(inout) :: sol_p

    integer(kind=ENTIER) :: j, id_sub_face, re
    real(kind=DOUBLE), dimension(3) :: norm
    real(kind=DOUBLE) :: rhol, rhor, vnl, vnr, pl, pr, al, ar
    real(kind=DOUBLE) :: lambda_l, lambda_r, sl, sr, ab_denom
    real(kind=DOUBLE), dimension(5) :: sol_l, sol_r, fl, fr, b_num

    b_num    = 0.0_DOUBLE
    ab_denom = 0.0_DOUBLE

    do j = 1, mesh%vert(id_vert)%n_sub_faces_neigh
      id_sub_face = mesh%vert(id_vert)%sub_face_neigh(j)
      re   = mesh%sub_face(id_sub_face)%right_elem_neigh

      norm = mesh%sub_face(id_sub_face)%norm

      !if( boundary_2d .and. abs(norm(3)) > 1e-8_DOUBLE ) cycle

      rhol = sol_w_lr(1, 1, j);  al = sound_speed_w(sol_w_lr(:, 1, j))
      vnl  = dot_product(sol_w_lr(2:4, 1, j), norm);  pl = sol_w_lr(5, 1, j)
      rhor = sol_w_lr(1, 2, j);  ar = sound_speed_w(sol_w_lr(:, 2, j))
      vnr  = dot_product(sol_w_lr(2:4, 2, j), norm);  pr = sol_w_lr(5, 2, j)

      lambda_l = max(al*rhol, sqrt(rhol*max(0.0_DOUBLE, pr - pl)), -rhol*(vnr - vnl))
      lambda_r = max(ar*rhor, sqrt(rhor*max(0.0_DOUBLE, pl - pr)), -rhor*(vnr - vnl))
      sl = vnl - lambda_l/rhol
      sr = vnr + lambda_r/rhor

      sol_l = primit_to_conserv(sol_w_lr(:, 1, j))
      sol_r = primit_to_conserv(sol_w_lr(:, 2, j))


      fl(1)   = vnl*sol_l(1)
      fl(2:4) = vnl*sol_l(2:4) + pl*norm
      fl(5)   = (sol_l(5) + pl)*vnl

      fr(1)   = vnr*sol_r(1)
      fr(2:4) = vnr*sol_r(2:4) + pr*norm
      fr(5)   = (sol_r(5) + pr)*vnr

      b_num    = b_num    + mesh%sub_face(id_sub_face)%area*(sr*sol_r - sl*sol_l + fl - fr)
      ab_denom = ab_denom + mesh%sub_face(id_sub_face)%area*(sr - sl)
    end do

    if (ab_denom > 0.0_DOUBLE) sol_p = b_num / ab_denom
  end subroutine compute_nodal_state_VILAR

  ! Compute sub-face fluxes for VILAR given nodal intermediate state sol_p.
  ! F_pf^-  = lr_flux(:,1),  F_pf^+  = -lr_flux(:,2)
  subroutine multi_point_vilar(sol_w_l, sol_w_r, n, lr_flux, sol_p, sl, sr)
    implicit none
    real(kind=DOUBLE), dimension(5), intent(in)    :: sol_w_l, sol_w_r, sol_p
    real(kind=DOUBLE), dimension(3), intent(in)    :: n
    real(kind=DOUBLE), dimension(5, 2), intent(inout) :: lr_flux
    real(kind=DOUBLE), intent(inout) :: sl, sr

    real(kind=DOUBLE) :: rhol, rhor, vnl, vnr, pl, pr, al, ar
    real(kind=DOUBLE) :: lambda_l, lambda_r
    real(kind=DOUBLE) :: sl_m, sl_p, sr_m, sr_p
    real(kind=DOUBLE), dimension(5) :: sol_l, sol_r, fl, fr

    rhol = sol_w_l(1);  al = sound_speed_w(sol_w_l)
    vnl  = dot_product(sol_w_l(2:4), n);  pl = sol_w_l(5)
    rhor = sol_w_r(1);  ar = sound_speed_w(sol_w_r)
    vnr  = dot_product(sol_w_r(2:4), n);  pr = sol_w_r(5)

    lambda_l = max(al*rhol, sqrt(rhol*max(0.0_DOUBLE, pr - pl)), -rhol*(vnr - vnl))
    lambda_r = max(ar*rhor, sqrt(rhor*max(0.0_DOUBLE, pl - pr)), -rhor*(vnr - vnl))
    sl = vnl - lambda_l/rhol
    sr = vnr + lambda_r/rhor

    sol_l = primit_to_conserv(sol_w_l)
    sol_r = primit_to_conserv(sol_w_r)

    fl(1)   = vnl*sol_l(1)
    fl(2:4) = vnl*sol_l(2:4) + pl*n
    fl(5)   = (sol_l(5) + pl)*vnl

    fr(1)   = vnr*sol_r(1)
    fr(2:4) = vnr*sol_r(2:4) + pr*n
    fr(5)   = (sol_r(5) + pr)*vnr

    sl_m = max(-sl, 0.0_DOUBLE)
    sl_p = max( sl, 0.0_DOUBLE)
    sr_m = max(-sr, 0.0_DOUBLE)
    sr_p = max( sr, 0.0_DOUBLE)

    !lr_flux(:, 1) = 0.5_DOUBLE*(fl+fr) - max(abs(sl), abs(sr))*(sol_r-sol_l)
    !lr_flux(:, 2) = -lr_flux(:, 1)
    lr_flux(:, 1) = fl - sl_m*(sol_p - sol_l) - sr_m*(sol_r - sol_p)
    lr_flux(:, 2) = -(fr - sl_p*(sol_p - sol_l) - sr_p*(sol_r - sol_p))
  end subroutine multi_point_vilar

  ! multi_point_ener of the silvia branch (nodal energy e_nodal), used by subfvsilvia
    subroutine multi_point_ener_silvia(sol_w_l, sol_w_r, n, lr_flux, vn_nodal, e_nodal, &
      lambda_l, lambda_r, sl, sr)
    implicit none

    real(kind=DOUBLE), intent(in) :: vn_nodal, e_nodal
    real(kind=DOUBLE), dimension(5), intent(in) :: sol_w_l, sol_w_r
    real(kind=DOUBLE), dimension(3), intent(in) :: n
    real(kind=DOUBLE), dimension(5) :: sol_l, sol_r
    real(kind=DOUBLE), intent(inout) :: lambda_l, lambda_r
    real(kind=DOUBLE), dimension(5, 2), intent(inout) :: lr_flux
    real(kind=DOUBLE), intent(inout) :: sl, sr

    real(kind=DOUBLE) :: rhol, rhor, vn_l, vn_r
    real(kind=DOUBLE) :: pl, pr, rhol_et, rhor_et
    real(kind=DOUBLE) :: v_et, el, er
    real(kind=DOUBLE) :: v_bar, pl_bar, pr_bar, pvl_bar, pvr_bar
    real(kind=DOUBLE), dimension(5) :: fl, fr
    real(kind=DOUBLE), dimension(5) :: sol_l_et, sol_r_et

    rhol = sol_w_l(1)
    vn_l = dot_product(sol_w_l(2:4), n)
    pl = sol_w_l(5)
    sol_l = primit_to_conserv(sol_w_l)
    el = sol_l(5)/rhol

    rhor = sol_w_r(1)
    vn_r = dot_product(sol_w_r(2:4), n)
    pr = sol_w_r(5)
    sol_r = primit_to_conserv(sol_w_r)
    er = sol_r(5)/rhor

    fl(1)   = vn_l*sol_l(1)
    fl(2:4) = vn_l*sol_l(2:4) + pl*n
    fl(5)   = (sol_l(5) + pl)*vn_l

    fr(1)   = vn_r*sol_r(1)
    fr(2:4) = vn_r*sol_r(2:4) + pr*n
    fr(5)   = (sol_r(5) + pr)*vn_r

    v_bar = (lambda_l*vn_l + lambda_r*vn_r - (pr - pl))/(lambda_r + lambda_l)

    v_et = vn_nodal

    rhol_et = 1.0_DOUBLE/(1.0_DOUBLE/rhol + (v_et - vn_l)/lambda_l)
    pl_bar = pl - lambda_l*(v_et - vn_l)
    pvl_bar = pl*vn_l - lambda_l*(e_nodal - el)

    sol_l_et(1)   = rhol_et
    sol_l_et(2:4) = rhol_et*(sol_w_l(2:4) + (v_et - vn_l)*n)
    !sol_l_et(5)   = rhol_et*(el + (pl*vn_l - pl_bar*v_et)/lambda_l)
    sol_l_et(5)   = rhol_et*e_nodal

    rhor_et = 1.0_DOUBLE/(1.0_DOUBLE/rhor + (vn_r - v_et)/lambda_r)
    pr_bar = pr + lambda_r*(v_et - vn_r)
    pvr_bar = pr*vn_r + lambda_r*(e_nodal - er)

    sol_r_et(1)   = rhor_et
    sol_r_et(2:4) = rhor_et*(sol_w_r(2:4) + (v_et - vn_r)*n)
    !sol_r_et(5)   = rhor_et*(er + (pr_bar*v_et - pr*vn_r)/lambda_r)
    sol_r_et(5)   = rhor_et*e_nodal

    if (rhol_et < 0.0_DOUBLE .or. rhor_et < 0.0_DOUBLE) then
      print *, "Negative specific volume MPCC !", rhol_et, rhor_et
      print*, rhol, rhor
      print*, lambda_l, lambda_r
      print*, sol_l_et(2:4)/rhol_et
      print*, sol_r_et(2:4)/rhor_et
      print*,"R"
      print*, 1.0_DOUBLE/rhor, (vn_r - v_et)/lambda_r
      error stop
    end if

    sl = vn_l - lambda_l/rhol
    sr = vn_r + lambda_r/rhor

    lr_flux(:, 1) = 0.5_DOUBLE*(fl + fr) - 0.5_DOUBLE* &
      (abs(sl)*(sol_l_et - sol_l) + &
      abs(v_et)*(sol_r_et - sol_l_et) + &
      abs(sr)*(sol_r - sol_r_et)) &
      - 0.5_DOUBLE*(/0.0_DOUBLE, (pr_bar - pl_bar)*n, pvr_bar - pvl_bar/)

    lr_flux(:, 2) = 0.5_DOUBLE*(fl + fr) - 0.5_DOUBLE* &
      (abs(sl)*(sol_l_et - sol_l) + &
      abs(v_et)*(sol_r_et - sol_l_et) + &
      abs(sr)*(sol_r - sol_r_et)) &
      + 0.5_DOUBLE*(/0.0_DOUBLE, (pr_bar - pl_bar)*n, pvr_bar - pvl_bar/)


    lr_flux(:, 2) = -lr_flux(:, 2)
  end subroutine multi_point_ener_silvia
end module ns_euler_rs_module
