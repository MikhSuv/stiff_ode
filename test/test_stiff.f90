! Tests of the methods for stiff systems on the test problems of the task:
! the van der Pol oscillator and the nonlinear system with coefficients of
! different orders.
program test_stiff
  use precision_mod, only: dp
  use adams, only: solve_adams_explicit
  use rosenbrock, only: solve_rosenbrock
  use predictor_corrector, only: solve_adams_predictor_corrector
  use test_stiff_problems
  use test_support
  implicit none

  integer, parameter :: n = 4

  ! Initial states of the problems.
  real(dp), parameter :: x0_van_der_pol(2) = [2.0_dp, 0.0_dp]
  real(dp), parameter :: x0_rates(3) = [1.0_dp, 0.0_dp, 0.0_dp]

  real(dp), allocatable :: x(:, :), x_ref(:, :)

  call check_van_der_pol()
  call check_rates()

  if (allocated(x)) deallocate(x)
  if (allocated(x_ref)) deallocate(x_ref)
  call finish()

contains
  ! Near the initial point (2, 0) of the limit cycle of the van der Pol
  ! oscillator with kappa = 1000 an eigenvalue of the Jacobian matrix is
  ! about -3e3. With h = 2.5e-4 the product h*lambda = -0.75 lies outside
  ! the stability region of the extrapolation Adams method of order 4, which
  ! ends at about -0.3, and inside the one of the interpolation method.
  ! Both methods for stiff systems stay on the limit cycle: up to t = 2 the
  ! solution does not leave the neighbourhood of the initial point, and the
  ! second component stays below 1e-2 there.
  subroutine check_van_der_pol()
    real(dp), parameter :: h = 2.5e-4_dp

    x = solve_rosenbrock(rhs_van_der_pol, x0_van_der_pol, h, 2.0_dp)
    x_ref = solve_adams_predictor_corrector(rhs_van_der_pol, x0_van_der_pol, &
      h, 2.0_dp, n)

    call assert_true(abs(x(size(x, 1), 1) - 2.0_dp) < 1.0e-2_dp, &
      'van der Pol: Rosenbrock method stays on the limit cycle')
    call assert_true(abs(x_ref(size(x_ref, 1), 1) - 2.0_dp) < 1.0e-2_dp, &
      'van der Pol: predictor-corrector method stays on the limit cycle')
    call assert_true(maxval(abs(x(:, 1) - x_ref(:, 1))) <= 1.0e-7_dp, &
      'van der Pol: the methods agree in x1')
    call assert_true(maxval(abs(x(:, 2) - x_ref(:, 2))) <= 2.0e-5_dp, &
      'van der Pol: the methods agree in x2')

    x_ref = solve_adams_explicit(rhs_van_der_pol, x0_van_der_pol, h, 0.0075_dp, n)
    call assert_true(abs(x_ref(31, 2)) > 1.0_dp, &
      'van der Pol: the extrapolation Adams method grows')
  end subroutine check_van_der_pol

  ! The eigenvalues of the Jacobian matrix of the nonlinear system with
  ! coefficients of different orders are about -1e7, so the predictor-corrector
  ! method is stable only for a step below 3e-7. With such a step it gives the
  ! same solution as the Rosenbrock method with h = 1e-4.
  subroutine check_rates()
    x = solve_adams_predictor_corrector(rhs_rates, x0_rates, 2.0e-7_dp, 0.01_dp, n)
    call assert_true(maxval(abs(x)) <= 1.0_dp, &
      'rates: predictor-corrector method is bounded')
    call assert_true(maxval(abs(sum(x, dim=2) - 1.0_dp)) <= 1.0e-11_dp, &
      'rates: predictor-corrector method keeps the sum of the components')

    x_ref = solve_rosenbrock(rhs_rates, x0_rates, 1.0e-4_dp, 0.01_dp)
    call assert_true( &
      maxval(abs(x(size(x, 1), :) - x_ref(size(x_ref, 1), :))) <= 1.0e-10_dp, &
      'rates: the methods agree at t = 0.01')
  end subroutine check_rates
end program
