! Accuracy, stability and API tests for the Rosenbrock method.
program test_rosenbrock
  use precision_mod, only: dp
  use rk4, only: solve_rk4
  use rosenbrock, only: solve_rosenbrock, alpha, beta, gamma
  use test_reference_problems
  use test_stiff_problems
  use test_support
  implicit none

  real(dp), parameter :: t_end = 1.0_dp
  real(dp), parameter :: h_coarse = 0.1_dp
  real(dp), parameter :: h_fine = 0.05_dp
  real(dp), parameter :: tol = 1.0e-13_dp

  ! Initial states of the stiff problems.
  real(dp), parameter :: x0_van_der_pol(2) = [2.0_dp, 0.0_dp]
  real(dp), parameter :: x0_rates(3) = [1.0_dp, 0.0_dp, 0.0_dp]

  real(dp), allocatable :: x(:, :), x_ref(:, :)
  real(dp) :: error_coarse, error_fine, ratio, z
  integer :: i

  call check_coefficients()
  call check_harmonic()
  call check_exp()
  call check_logistic()
  call check_linear_problem()
  call check_stiff_decay()
  call check_van_der_pol()
  call check_rates()
  call check_zero_rhs()
  call check_grid()

  if (allocated(x)) deallocate(x)
  if (allocated(x_ref)) deallocate(x_ref)
  call finish()

contains
  ! The coefficients satisfy the order conditions that
  ! follow from expanding the scheme in powers of h up to h**2
  ! and comparing it with the Taylor series of the exact solution:
  !   alpha + gamma = 1/2,  gamma**2 = 1/3,
  !   alpha*gamma + alpha**2 + beta = 1/6.
  subroutine check_coefficients()
    real(dp) :: sqrt3

    sqrt3 = sqrt(3.0_dp)

    call assert_close(alpha, 0.5_dp + 1.0_dp / sqrt3, tol, &
      'coefficients: alpha as in the task')
    call assert_close(beta, -(1.0_dp + 2.0_dp * sqrt3) / 12.0_dp, tol, &
      'coefficients: beta as in the task')
    call assert_close(gamma, -1.0_dp / sqrt3, tol, &
      'coefficients: gamma as in the task')

    call assert_close(alpha + gamma, 0.5_dp, tol, &
      'order condition: alpha + gamma = 1/2')
    call assert_close(gamma**2, 1.0_dp / 3.0_dp, tol, &
      'order condition: gamma^2 = 1/3')
    call assert_close(alpha * gamma + alpha**2 + beta, 1.0_dp / 6.0_dp, tol, &
      'order condition: alpha*gamma + alpha^2 + beta = 1/6')
  end subroutine check_coefficients

  ! The method is of the third order: the error drops about 8 times when the
  ! step is halved.
  subroutine check_harmonic()
    x = solve_rosenbrock(rhs_harmonic, [0.0_dp, 1.0_dp], h_coarse, t_end)
    error_coarse = max(max_error_component(x, h_coarse, 1, exact_sin), &
      max_error_component(x, h_coarse, 2, exact_cos))

    x = solve_rosenbrock(rhs_harmonic, [0.0_dp, 1.0_dp], h_fine, t_end)
    error_fine = max(max_error_component(x, h_fine, 1, exact_sin), &
      max_error_component(x, h_fine, 2, exact_cos))

    call assert_true(error_coarse < 1.0e-4_dp, 'harmonic: coarse error < 1e-4')
    call assert_true(error_fine < 1.0e-5_dp, 'harmonic: fine error < 1e-5')
    ratio = error_coarse / error_fine
    call assert_true(ratio > 4.0_dp .and. ratio < 16.0_dp, &
      'harmonic: third-order convergence')
  end subroutine check_harmonic

  subroutine check_exp()
    x = solve_rosenbrock(rhs_exp, [1.0_dp], h_coarse, t_end)
    error_coarse = max_error_1d(x, h_coarse, exact_exp)

    x = solve_rosenbrock(rhs_exp, [1.0_dp], h_fine, t_end)
    error_fine = max_error_1d(x, h_fine, exact_exp)

    call assert_true(error_coarse < 3.0e-4_dp, 'exp: coarse error < 3e-4')
    call assert_true(error_fine < 4.0e-5_dp, 'exp: fine error < 4e-5')
    ratio = error_coarse / error_fine
    call assert_true(ratio > 4.0_dp .and. ratio < 16.0_dp, &
      'exp: third-order convergence')
  end subroutine check_exp

  ! The logistic equation is nonlinear, so here the Jacobian matrix changes
  ! from step to step.
  subroutine check_logistic()
    x = solve_rosenbrock(rhs_logistic, [0.5_dp], h_coarse, t_end)
    error_coarse = max_error_1d(x, h_coarse, exact_logistic)

    x = solve_rosenbrock(rhs_logistic, [0.5_dp], h_fine, t_end)
    error_fine = max_error_1d(x, h_fine, exact_logistic)

    call assert_true(error_coarse < 1.0e-6_dp, 'logistic: coarse error < 1e-6')
    call assert_true(error_fine < 2.0e-7_dp, 'logistic: fine error < 2e-7')
    ratio = error_coarse / error_fine
    call assert_true(ratio > 4.0_dp .and. ratio < 16.0_dp, &
      'logistic: third-order convergence')
  end subroutine check_logistic

  ! For the linear problem x' = lambda*x every step multiplies x by the
  ! stability function of the method
  !   R(z) = (1 + (1 - alpha)*z + (gamma - beta)*z**2) /
  !          (1 - alpha*z - beta*z**2),
  ! z = h*lambda. The Jacobian matrix is computed by finite differences, so
  ! the relation holds up to its error.
  subroutine check_linear_problem()
    ! lambda = 1, z = 0.1.
    x = solve_rosenbrock(rhs_exp, [1.0_dp], h_coarse, 0.3_dp)
    z = h_coarse
    call assert_close(x(2, 1), stability(z), 1.0e-7_dp, 'exp: first step is R(z)')
    call assert_close(x(3, 1), stability(z)**2, 1.0e-7_dp, &
      'exp: second step is R(z)^2')
    call assert_close(x(4, 1), stability(z)**3, 1.0e-7_dp, &
      'exp: third step is R(z)^3')

    ! lambda = -decay_rate, z = -4.
    x = solve_rosenbrock(rhs_decay, [1.0_dp], 0.2_dp, 0.6_dp)
    z = -decay_rate * 0.2_dp
    call assert_close(x(2, 1), stability(z), 1.0e-7_dp, &
      'decay: first step is R(z)')
    call assert_close(x(3, 1), stability(z)**2, 1.0e-7_dp, &
      'decay: second step is R(z)^2')
    call assert_close(x(4, 1), stability(z)**3, 1.0e-7_dp, &
      'decay: third step is R(z)^3')
  end subroutine check_linear_problem

  ! For x' = -decay_rate*x with decay_rate*h = 4 the fourth-order Runge-Kutta
  ! method multiplies x by 5 on every step, while the Rosenbrock method is
  ! stable.
  subroutine check_stiff_decay()
    x_ref = solve_rk4(rhs_decay, [1.0_dp], 0.2_dp, t_end)
    call assert_true(abs(x_ref(6, 1)) > 1.0e3_dp, 'decay: RK4 grows')

    x = solve_rosenbrock(rhs_decay, [1.0_dp], 0.2_dp, t_end)
    call assert_true(maxval(abs(x)) <= 1.0_dp, &
      'decay: Rosenbrock method is bounded')
    call assert_true(abs(x(6, 1)) < 1.0e-3_dp, 'decay: Rosenbrock method decays')
  end subroutine check_stiff_decay

  ! The van der Pol oscillator with kappa = 1000 is stiff, but the step
  ! h = 1e-3 is small enough for the Rosenbrock method: the solution is close
  ! to the RK4 one computed with a hundred times smaller step.
  subroutine check_van_der_pol()
    x = solve_rosenbrock(rhs_van_der_pol, x0_van_der_pol, 1.0e-3_dp, t_end)
    x_ref = solve_rk4(rhs_van_der_pol, x0_van_der_pol, 1.0e-5_dp, t_end)

    call assert_equal_int(size(x_ref, 1), 100 * size(x, 1) - 99, &
      'van der Pol: the grids of the two solutions match')
    call assert_true(maxval(abs(x(:, 1) - x_ref(::100, 1))) < 1.0e-6_dp, &
      'van der Pol: close to the RK4 solution with h = 1e-5 (x1)')
    call assert_true(maxval(abs(x(:, 2) - x_ref(::100, 2))) < 1.0e-3_dp, &
      'van der Pol: close to the RK4 solution with h = 1e-5 (x2)')
  end subroutine check_van_der_pol

  ! The nonlinear system with coefficients of different orders is stiff:
  ! with h = 0.1 the RK4 solution grows on the first step already, while the
  ! Rosenbrock solution stays bounded, keeps the sum of the components up to
  ! round-off errors of the linear system solver and is close to the solution
  ! computed with a ten times smaller step.
  subroutine check_rates()
    x_ref = solve_rk4(rhs_rates, x0_rates, 0.1_dp, 0.1_dp)
    call assert_true(abs(x_ref(2, 2)) > 1.0e10_dp, &
      'rates: RK4 grows on the first step')

    x = solve_rosenbrock(rhs_rates, x0_rates, 0.1_dp, t_end)
    call assert_true(maxval(abs(x)) <= 1.0_dp, &
      'rates: Rosenbrock method is bounded')
    call assert_true(maxval(abs(sum(x, dim=2) - 1.0_dp)) < 1.0e-11_dp, &
      'rates: sum of the components is conserved')

    x_ref = solve_rosenbrock(rhs_rates, x0_rates, 1.0e-2_dp, t_end)
    call assert_true(maxval(abs(x(11, :) - x_ref(101, :))) < 2.0e-2_dp, &
      'rates: close to the solution with h = 1e-2')
  end subroutine check_rates

  subroutine check_zero_rhs()
    x = solve_rosenbrock(rhs_zero, [1.0_dp, -2.0_dp], 0.5_dp, 2.0_dp)

    call assert_equal_int(size(x, 1), 5, 'zero RHS: n+1 rows for t_end/h = 4')
    call assert_equal_int(size(x, 2), 2, 'zero RHS: component count')
    do i = 1, 5
      call assert_vector_close(x(i, :), [1.0_dp, -2.0_dp], 1.0e-15_dp, &
        'zero RHS keeps the state constant')
    end do
  end subroutine check_zero_rhs

  subroutine check_grid()
    x = solve_rosenbrock(rhs_zero, [1.0_dp], 0.1_dp, 0.0_dp)
    call assert_equal_int(size(x, 1), 1, 't_end = 0: single row')

    x = solve_rosenbrock(rhs_zero, [1.0_dp], 0.1_dp, 0.05_dp)
    call assert_equal_int(size(x, 1), 1, 't_end < h: single row')

    x = solve_rosenbrock(rhs_zero, [1.0_dp], 0.3_dp, t_end)
    call assert_equal_int(size(x, 1), 4, 'h = 0.3: n = 3 (floor)')

    ! In double precision 0.7/0.1 = 6.999999999999999; the last step must not
    ! be lost because of that.
    x = solve_rosenbrock(rhs_zero, [1.0_dp], 0.1_dp, 0.7_dp)
    call assert_equal_int(size(x, 1), 8, 'h = 0.1, t_end = 0.7: n = 7 (round-off)')
  end subroutine check_grid

  ! Stability function of the method for the linear problem x' = lambda*x
  ! with z = h*lambda: one step multiplies x by stability(z).
  pure function stability(z) result(r)
    real(dp), intent(in) :: z
    real(dp) :: r

    r = (1.0_dp + (1.0_dp - alpha) * z + (gamma - beta) * z**2) / &
      (1.0_dp - alpha * z - beta * z**2)
  end function stability
end program
