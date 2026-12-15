module adams
  use precision_mod, only: dp
  use rhs_function_interface, only: ode_rhs
  use rk4, only: solve_rk4
  use step_count, only: number_of_steps
  use newton_nd, only: newton_solve

  implicit none
  private

  public :: adams_explicit_coeffs, adams_implicit_coeffs
  public :: solve_adams_explicit, solve_adams_implicit

  ! Newton iteration in the implicit method: the iteration limit passed to
  ! newton_solve and the tolerance of the residual check made after it returns
  ! (newton_solve reports a failure only by printing a message).
  integer, parameter :: newton_max_iter = 50
  real(dp), parameter :: newton_tol = 1.0e3_dp * epsilon(1.0_dp)

  ! Data of the current step of the implicit method, used by adams_residual.
  ! Fortran has no closures, so the residual function handed to newton_solve
  ! takes the step data from these module variables.
  procedure(ode_rhs), pointer :: step_f => null()
  real(dp) :: step_h, step_t_next, step_b_new
  real(dp), allocatable :: step_x(:), step_history(:)

contains
  ! Coefficients p(0:n) of the polynomial
  !   P(z) = product_{m=lo}^{lo+n-1} (z + m),
  ! where p(k) multiplies z**k.
  pure function polynomial_product(lo, n) result(p)
    integer, intent(in) :: lo, n
    real(dp) :: p(0:n)
    integer :: m, k, deg

    p = 0.0_dp
    p(0) = 1.0_dp
    deg = 0

    do m = lo, lo + n - 1
      ! Multiply the current polynomial by (z + m).  The loop runs downwards
      ! so that p(k-1) still holds the value from the previous degree; the
      ! constant term is updated separately.
      do k = deg + 1, 1, -1
        p(k) = p(k - 1) + real(m, dp) * p(k)
      end do
      p(0) = real(m, dp) * p(0)
      deg = deg + 1
    end do
  end function polynomial_product

  ! Table of factorials: f(k) = k! for k = 0..n-1.
  pure function factorial_table(n) result(f)
    integer, intent(in) :: n
    real(dp) :: f(0:n-1)
    integer :: k

    f(0) = 1.0_dp
    do k = 1, n - 1
      f(k) = f(k - 1) * real(k, dp)
    end do
  end function factorial_table

  ! Generic Adams weights for nodes z = -j, j = lo..lo+n-1.
  ! The result is indexed by j and has the same bounds as the node range.
  pure function adams_coeffs(lo, n) result(w)
    integer, intent(in) :: lo, n
    real(dp) :: w(lo:lo+n-1)
    real(dp) :: p(0:n), q(0:n-1), fact(0:n-1)
    real(dp) :: sgn, integral
    integer :: j, k, i

    if (n < 1) error stop 'adams_coeffs: n must be positive'

    ! With a single node the interpolating polynomial is constant.
    if (n == 1) then
      w(lo) = 1.0_dp
      return
    end if

    p = polynomial_product(lo, n)
    fact = factorial_table(n)

    do j = lo, lo + n - 1
      k = j - lo

      ! Synthetic division of P(z) by (z + j): P = (z + j) * q.
      ! The recurrence q(i-1) = p(i) - j*q(i) follows from
      ! p(i) = q(i-1) + j*q(i).
      q(n - 1) = p(n)
      do i = n - 1, 1, -1
        q(i - 1) = p(i) - real(j, dp) * q(i)
      end do

      ! Integral of q over [0, 1].
      integral = 0.0_dp
      do i = 0, n - 1
        integral = integral + q(i) / real(i + 1, dp)
      end do

      ! (-1)^k, where k = j - lo.
      sgn = merge(1.0_dp, -1.0_dp, mod(k, 2) == 0)
      w(j) = sgn * integral / (fact(k) * fact(n - 1 - k))
    end do
  end function adams_coeffs

  ! Adams-Bashforth weights A(0:n-1); A(j) multiplies f(t_i - j*h).
  pure function adams_explicit_coeffs(n) result(A)
    integer, intent(in) :: n
    real(dp) :: A(0:n-1)

    A = adams_coeffs(0, n)
  end function adams_explicit_coeffs

  ! Adams-Moulton weights B(-1:n-2); B(j) multiplies f(t_i - j*h).
  pure function adams_implicit_coeffs(n) result(B)
    integer, intent(in) :: n
    real(dp) :: B(-1:n-2)

    B = adams_coeffs(-1, n)
  end function adams_implicit_coeffs

  ! Integrate the system from t = 0 to t_end with the extrapolation Adams
  ! method of order n:
  !
  !   X_{i+1} = X_i + h * sum_{j=0}^{n-1} A_{nj} f(t_{i-j}, X_{i-j}).
  !
  ! The first n-1 steps are made by RK4 to start the method.
  ! The values of f at the previous points are stored, so the method needs a
  ! single evaluation of f per step.
  !
  ! Arguments:
  !   f     - right-hand side of the system;
  !   x_0   - initial state X(0);
  !   h     - constant integration step;
  !   t_end - end of the integration interval;
  !   n     - order of the method.
  ! Result:
  !   x - array of shape (0:m, size(x_0)); row i stores X(t_i), t_i = i*h.
  function solve_adams_explicit(f, x_0, h, t_end, n) result(x)
    procedure(ode_rhs) :: f
    real(dp), intent(in) :: x_0(:)
    real(dp), intent(in) :: h
    real(dp), intent(in) :: t_end
    integer, intent(in) :: n
    real(dp), allocatable :: x(:, :)

    real(dp) :: A(0:n-1)
    real(dp) :: f_hist(0:n-1, size(x_0))
    real(dp), allocatable :: startup(:, :)
    integer :: m, i, j, d

    if (h <= 0.0_dp) error stop 'solve_adams_explicit: step h must be positive'
    if (t_end < 0.0_dp) error stop 'solve_adams_explicit: t_end must be non-negative'
    if (n < 1) error stop 'solve_adams_explicit: order n must be positive'

    d = size(x_0)
    m = number_of_steps(t_end, h)

    ! Too few steps to start the method: RK4 integrates the whole interval.
    if (m < n - 1) then
      x = solve_rk4(f, x_0, h, t_end)
      return
    end if

    ! The coefficients of the method.
    A = adams_explicit_coeffs(n)

    ! The first n-1 steps are made by RK4; they give the points 0..n-1.
    startup = solve_rk4(f, x_0, h, real(n - 1, dp) * h)
    allocate(x(0:m, d))
    x(0:n-1, :) = startup

    ! f_hist(j, :) = f(t_{n-1-j}, X_{n-1-j}) for j = 0..n-1.
    do j = 0, n - 1
      f_hist(j, :) = f(real(n - 1 - j, dp) * h, x(n - 1 - j, :))
    end do

    do i = n - 1, m - 1
      ! X_{i+1} from the stored values f(t_{i-j}, X_{i-j}), j = 0..n-1.
      x(i + 1, :) = x(i, :) + h * matmul(A, f_hist)

      ! Shift the history so that f_hist(j, :) is f(t_{i+1-j}, X_{i+1-j}).
      do j = n - 1, 1, -1
        f_hist(j, :) = f_hist(j - 1, :)
      end do
      f_hist(0, :) = f(real(i + 1, dp) * h, x(i + 1, :))
    end do
  end function solve_adams_explicit

  ! Integrate the system from t = 0 to t_end with the interpolation Adams
  ! method of order n:
  !
  !   X_{i+1} = X_i + h * sum_{j=-1}^{n-2} B_{nj} f(t_{i-j}, X_{i-j}).
  !
  ! The first n-1 steps are made by RK4 to start the method.
  ! The coefficient B_{n,-1} multiplies f at the unknown point X_{i+1}, so
  ! every step solves a system of nonlinear equations with Newton's method.
  ! The initial guess for it is the step of the extrapolation
  ! method of the same order (predictor). Like the extrapolation method, this
  ! one stores the values of f at the previous points.
  !
  ! Arguments:
  !   f     - right-hand side of the system;
  !   x_0   - initial state X(0);
  !   h     - constant integration step;
  !   t_end - end of the integration interval;
  !   n     - order of the method.
  ! Result:
  !   x - array of shape (0:m, size(x_0)); row i stores X(t_i), t_i = i*h.
  !
  ! The program stops with an error if Newton's method does not converge.
  function solve_adams_implicit(f, x_0, h, t_end, n, max_iter) result(x)
    procedure(ode_rhs) :: f
    real(dp), intent(in) :: x_0(:)
    real(dp), intent(in) :: h
    real(dp), intent(in) :: t_end
    integer, intent(in) :: n
    real(dp), allocatable :: x(:, :)
    integer, intent(in), optional :: max_iter

    real(dp) :: A(0:n-1), B(-1:n-2)
    real(dp) :: f_hist(0:n-1, size(x_0))
    real(dp) :: y_pred(size(x_0)), y_new(size(x_0))
    real(dp), allocatable :: startup(:, :)
    integer :: m, i, j, d
    integer :: iterations

    iterations = newton_max_iter
    if(present(max_iter)) iterations = max_iter

    if (h <= 0.0_dp) error stop 'solve_adams_implicit: step h must be positive'
    if (t_end < 0.0_dp) error stop 'solve_adams_implicit: t_end must be non-negative'
    if (n < 1) error stop 'solve_adams_implicit: order n must be positive'

    d = size(x_0)
    m = number_of_steps(t_end, h)

    ! Too few steps to start the method: RK4 integrates the whole interval.
    if (m < n - 1) then
      x = solve_rk4(f, x_0, h, t_end)
      return
    end if

    ! The coefficients of the method and of the predictor.
    A = adams_explicit_coeffs(n)
    B = adams_implicit_coeffs(n)

    ! The first n-1 steps are made by RK4; they give the points 0..n-1.
    startup = solve_rk4(f, x_0, h, real(n - 1, dp) * h)
    allocate(x(0:m, d))
    x(0:n-1, :) = startup

    ! f_hist(j, :) = f(t_{n-1-j}, X_{n-1-j}) for j = 0..n-1.
    do j = 0, n - 1
      f_hist(j, :) = f(real(n - 1 - j, dp) * h, x(n - 1 - j, :))
    end do

    ! The part of the step data that is the same for every step.
    step_f => f
    step_h = h
    step_b_new = B(-1)
    allocate(step_x(d), step_history(d))

    do i = n - 1, m - 1
      step_t_next = real(i + 1, dp) * h
      step_x = x(i, :)

      ! The known part of the sum: the terms with j = 0..n-2.
      step_history = 0.0_dp
      do j = 0, n - 2
        step_history = step_history + B(j) * f_hist(j, :)
      end do

      ! Predictor: the step of the extrapolation method.
      y_pred = x(i, :) + h * matmul(A, f_hist)

      ! Corrector: Newton's method for the implicit relation.
      y_new = newton_solve(adams_residual, y_pred, iterations)
      if (.not. all(abs(adams_residual(y_new)) < &
          newton_tol * max(1.0_dp, maxval(abs(y_new))))) then
        error stop 'solve_adams_implicit: Newton method did not converge'
      end if
      x(i + 1, :) = y_new

      ! Shift the history so that f_hist(j, :) is f(t_{i+1-j}, X_{i+1-j}).
      do j = n - 1, 1, -1
        f_hist(j, :) = f_hist(j - 1, :)
      end do
      f_hist(0, :) = f(step_t_next, y_new)
    end do

    step_f => null()
    deallocate(step_x, step_history)
  end function solve_adams_implicit

  ! Residual of the implicit Adams relation at a candidate y for the point
  ! X_{i+1}; the step data is set by solve_adams_implicit:
  !
  !   g(y) = y - X_i
  !        - h*(B_{n,-1}*f(t_{i+1}, y) + sum_{j=0}^{n-2} B_{nj}*f(t_{i-j}, X_{i-j})).
  !
  ! The interface matches vector_func from newton_nd.
  function adams_residual(y) result(g)
    real(dp), intent(in) :: y(:)
    real(dp) :: g(size(y))

    g = y - step_x - step_h * (step_b_new * step_f(step_t_next, y) + step_history)
  end function adams_residual
end module adams
