! Rosenbrock method with a quadratic matrix polynomial for the autonomous
! Cauchy problem
!   dX/dt = f(X),  X(0) = x_0,
! with a constant step h:
!
!   (E - alpha*h*J - beta*h^2*J^2) (X_{i+1} - X_i)/h = f(X_i + gamma*h*f(X_i)),
!
! where J = df/dX(X_i) is the Jacobian matrix of the system. It is computed
! by finite differences.
module rosenbrock
  use precision_mod
  use rhs_function_interface
  use derivative_matrix, only: calc_derivatives
  use step_count, only: number_of_steps
  use Gaussian_elimination, only: solve_linear_system

  implicit none
  private

  public :: solve_rosenbrock
  public :: alpha, beta, gamma

  ! Coefficients of the method.
  real(dp), parameter :: alpha = 0.5_dp + 1.0_dp / sqrt(3.0_dp)
  real(dp), parameter :: beta = -(1.0_dp + 2.0_dp * sqrt(3.0_dp)) / 12.0_dp
  real(dp), parameter :: gamma = -1.0_dp / sqrt(3.0_dp)

  ! Data of the current step, used by rhs_at_step_time. Fortran has no
  ! closures, so the function handed to calc_derivatives takes the
  ! right-hand side and the time from these module variables.
  procedure(ode_rhs), pointer :: step_f => null()
  real(dp) :: step_t

contains
  ! Integrate the system from t = 0 to t_end.
  !
  ! Arguments:
  !   f     - right-hand side of the system; it must not depend on t;
  !   x_0   - initial state X(0);
  !   h     - constant integration step;
  !   t_end - end of the integration interval.
  ! Result:
  !   x - array of shape (0:n, size(x_0)); row i stores X(t_i), t_i = i*h.
  !
  ! The number of steps n is number_of_steps(t_end, h).
  function solve_rosenbrock(f, x_0, h, t_end) result(x)
    procedure(ode_rhs) :: f
    real(dp), intent(in) :: x_0(:)
    real(dp), intent(in) :: h
    real(dp), intent(in) :: t_end
    real(dp), allocatable :: x(:, :)

    integer :: n, i, j, d
    real(dp) :: jac(size(x_0), size(x_0)), A(size(x_0), size(x_0))
    real(dp) :: f_x(size(x_0)), b(size(x_0)), k(size(x_0))

    if (h <= 0.0_dp) error stop 'solve_rosenbrock: step h must be positive'
    if (t_end < 0.0_dp) error stop 'solve_rosenbrock: t_end must be non-negative'

    d = size(x_0)

    n = number_of_steps(t_end, h)

    ! n steps produce n+1 points: t_0 = 0, ..., t_n = n*h.
    allocate(x(0:n, d))
    x(0, :) = x_0

    step_f => f

    do i = 1, n
      ! Current time t_i at which the state x(i-1, :) is known.
      step_t = real(i - 1, dp) * h

      ! Jacobian matrix J = df/dX(X_i) and the matrix
      ! A = E - alpha*h*J - beta*h^2*J^2.
      jac = calc_derivatives(x(i - 1, :), rhs_at_step_time)
      A = -alpha * h * jac - beta * h**2 * matmul(jac, jac)
      do j = 1, d
        A(j, j) = A(j, j) + 1.0_dp
      end do

      ! Right-hand side b = f(X_i + gamma*h*f(X_i)).
      f_x = f(step_t, x(i - 1, :))
      b = f(step_t, x(i - 1, :) + gamma * h * f_x)

      ! The system A*k = b for the increment k = (X_{i+1} - X_i)/h.
      k = solve_linear_system(A, b, "choice")

      x(i, :) = x(i - 1, :) + h * k
    end do

    step_f => null()
  end function solve_rosenbrock

  ! Right-hand side of the system at the time of the current step; the step
  ! data is set by solve_rosenbrock. The interface matches vector_func from
  ! newton_nd.
  function rhs_at_step_time(x) result(y)
    real(dp), intent(in) :: x(:)
    real(dp) :: y(size(x))

    y = step_f(step_t, x)
  end function rhs_at_step_time
end module rosenbrock
