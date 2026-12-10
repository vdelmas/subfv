! Anderson acceleration of the pseudo-time iteration U_{k+1} = G(U_k), G being one
! point-implicit step (D. G. Anderson, J. ACM 12, 1965 ; Walker & Ni, SIAM J. Numer. Anal. 49, 2011).
!
! With f_k = G(U_k) - U_k and the last m differences
!   dF_i = f_{j+1} - f_j ,  dG_i = G(U_{j+1}) - G(U_j),
! gamma minimises || f_k - sum_i gamma_i dF_i || and the update is
!   U_{k+1} = G(U_k) - sum_i gamma_i dG_i .
! Same fixed point as G (f = 0 <=> R = 0); for a linear G it is equivalent to GMRES.
! If the accelerated state is not admissible in some cell, G(U_k) is kept and the history restarts.
module ns_anderson_module
  use precision_module
  use mesh_module
  implicit none
  private
  public :: anderson_update

  integer, save :: m_max = 0, n_hist = 0, slot = 0
  logical, save :: have_old = .false.
  ! history of differences, (5, n_elems, m) ; previous f and G
  real(kind=DOUBLE), dimension(:, :, :), allocatable, save :: df, dg
  real(kind=DOUBLE), dimension(:, :), allocatable, save :: f_old, g_old
  ! Gram matrix of the stored dF, updated one row per iteration
  real(kind=DOUBLE), dimension(:, :), allocatable, save :: gram_s
  ! scale of each conservative variable in the inner product (RMS at activation)
  real(kind=DOUBLE), dimension(5), save :: scal

contains

  ! u_k: state before the step ; sol: G(u_k) on entry, accelerated state on exit.
  ! n_used: number of differences used (0 = plain step) ; restarted: fallback to G(u_k)
  subroutine anderson_update(mesh, depth, u_k, sol, num_procs, n_used, restarted)
    use mpi
    use linear_solver_module, only: svd_solve_lapack
    use ns_euler_primitives_module, only: conserv_to_primit
    implicit none
    type(mesh_type), intent(in) :: mesh
    integer(kind=ENTIER), intent(in) :: depth, num_procs
    real(kind=DOUBLE), dimension(5, mesh%n_elems), intent(in) :: u_k
    real(kind=DOUBLE), dimension(5, mesh%n_elems), intent(inout) :: sol
    integer(kind=ENTIER), intent(out) :: n_used
    logical, intent(out) :: restarted

    real(kind=DOUBLE), dimension(:, :), allocatable :: f, g_k
    real(kind=DOUBLE), dimension(:, :), allocatable :: gram
    real(kind=DOUBLE), dimension(:), allocatable :: rhs, gam
    real(kind=DOUBLE), dimension(5) :: w
    integer(kind=ENTIER) :: i, j, c, mpi_ierr, n_bad

    if (m_max == 0) call anderson_init(mesh, depth, u_k, num_procs)
    restarted = .false.

    allocate(f(5, mesh%n_elems), g_k(5, mesh%n_elems))
    g_k = sol
    f = 0.0_DOUBLE
    do c = 1, mesh%n_elems
      if (.not. mesh%elem(c)%is_ghost) f(:, c) = g_k(:, c) - u_k(:, c)
    end do

    ! 1. store the newest differences in a circular buffer of m columns (columns 1..n_hist are filled)
    if (have_old) then
      slot = mod(slot, m_max) + 1
      df(:, :, slot) = f - f_old
      dg(:, :, slot) = g_k - g_old
      n_hist = min(n_hist + 1, m_max)
      allocate(rhs(n_hist))
      do j = 1, n_hist
        rhs(j) = dot_w(mesh, df(:, :, slot), df(:, :, j))
      end do
      if (num_procs > 1) &
        call MPI_ALLREDUCE(MPI_IN_PLACE, rhs, n_hist, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD, mpi_ierr)
      gram_s(slot, 1:n_hist) = rhs
      gram_s(1:n_hist, slot) = rhs
      deallocate(rhs)
    end if
    f_old = f
    g_old = g_k
    have_old = .true.
    n_used = n_hist
    if (n_hist == 0) return

    ! 2. normal equations of the least-squares problem (inner products over owned cells)
    allocate(gram(n_hist, n_hist), rhs(n_hist), gam(n_hist))
    gram = gram_s(1:n_hist, 1:n_hist)
    do i = 1, n_hist
      rhs(i) = dot_w(mesh, df(:, :, i), f)
    end do
    if (num_procs > 1) &
      call MPI_ALLREDUCE(MPI_IN_PLACE, rhs, n_hist, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD, mpi_ierr)
    ! minimum-norm solution: a rank-deficient history does not stop the iteration
    call svd_solve_lapack(gram, gam, rhs, n_hist)

    ! 3. accelerated state
    do c = 1, mesh%n_elems
      if (mesh%elem(c)%is_ghost) cycle
      do i = 1, n_hist
        sol(:, c) = sol(:, c) - gam(i)*dg(:, c, i)
      end do
    end do

    ! 4. admissibility (same criterion as max_omega_for_positivity), else keep G(u_k)
    n_bad = 0
    do c = 1, mesh%n_elems
      if (mesh%elem(c)%is_ghost) cycle
      w = conserv_to_primit(sol(:, c))
      if (.not. (w(1) > 1e-17_DOUBLE .and. w(5) > 1e-17_DOUBLE)) n_bad = n_bad + 1
    end do
    if (num_procs > 1) &
      call MPI_ALLREDUCE(MPI_IN_PLACE, n_bad, 1, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, mpi_ierr)
    if (n_bad > 0) then
      sol = g_k
      n_hist = 0
      slot = 0
      restarted = .true.
    end if
  end subroutine anderson_update

  subroutine anderson_init(mesh, depth, u, num_procs)
    use mpi
    implicit none
    type(mesh_type), intent(in) :: mesh
    integer(kind=ENTIER), intent(in) :: depth, num_procs
    real(kind=DOUBLE), dimension(5, mesh%n_elems), intent(in) :: u
    real(kind=DOUBLE), dimension(6) :: acc
    integer(kind=ENTIER) :: c, mpi_ierr

    m_max = depth
    allocate(df(5, mesh%n_elems, m_max), dg(5, mesh%n_elems, m_max))
    allocate(f_old(5, mesh%n_elems), g_old(5, mesh%n_elems), gram_s(m_max, m_max))
    gram_s = 0.0_DOUBLE
    df = 0.0_DOUBLE; dg = 0.0_DOUBLE
    ! RMS of rho, |rho u| (one scale for the three components) and rho E, plus the cell count
    acc = 0.0_DOUBLE
    do c = 1, mesh%n_elems
      if (mesh%elem(c)%is_ghost) cycle
      acc(1) = acc(1) + u(1, c)**2
      acc(2) = acc(2) + u(2, c)**2 + u(3, c)**2 + u(4, c)**2
      acc(5) = acc(5) + u(5, c)**2
      acc(6) = acc(6) + 1.0_DOUBLE
    end do
    if (num_procs > 1) call MPI_ALLREDUCE(MPI_IN_PLACE, acc, 6, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD, mpi_ierr)
    scal(1) = sqrt(acc(1)/acc(6))
    scal(2:4) = sqrt(acc(2)/acc(6))
    scal(5) = sqrt(acc(5)/acc(6))
  end subroutine anderson_init

  ! weighted inner product over the owned cells of this rank
  function dot_w(mesh, a, b) result(s)
    implicit none
    type(mesh_type), intent(in) :: mesh
    real(kind=DOUBLE), dimension(5, mesh%n_elems), intent(in) :: a, b
    real(kind=DOUBLE) :: s
    integer(kind=ENTIER) :: c
    s = 0.0_DOUBLE
    do c = 1, mesh%n_elems
      if (.not. mesh%elem(c)%is_ghost) s = s + sum(a(:, c)*b(:, c)/scal**2)
    end do
  end function dot_w

end module ns_anderson_module
