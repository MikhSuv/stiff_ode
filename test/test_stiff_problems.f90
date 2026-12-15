! Stiff test problems of the task.
module test_stiff_problems
  use precision_mod, only: dp
  implicit none
  private

  public :: van_der_pol_kappa, rhs_van_der_pol
  public :: rhs_rates

  ! Parameter kappa of the van der Pol oscillator. With kappa = 1000 the
  ! eigenvalues of the Jacobian matrix on the limit cycle reach -3e3, so
  ! the system is stiff already on the slow parts of the cycle.
  real(dp), parameter :: van_der_pol_kappa = 1000.0_dp

contains
  ! Van der Pol oscillator
  !   x'' - kappa*(1 - x**2)*x' + x = 0
  ! written as a first-order system with x1 = x, x2 = x'.
  function rhs_van_der_pol(t, x) result(dx)
    real(dp), intent(in) :: t
    real(dp), intent(in) :: x(:)
    real(dp) :: dx(size(x))

    dx(1) = x(2)
    dx(2) = van_der_pol_kappa * (1.0_dp - x(1) * x(1)) * x(2) - x(1)
  end function rhs_van_der_pol

  ! Nonlinear system with coefficients of different orders. The right-hand
  ! side sums up to zero, so x1 + x2 + x3 is conserved.
  function rhs_rates(t, x) result(dx)
    real(dp), intent(in) :: t
    real(dp), intent(in) :: x(:)
    real(dp) :: dx(size(x))

    dx(1) = -0.05_dp * x(1) + 1.0e4_dp * x(2) * x(3)
    dx(2) = 0.05_dp * x(1) - 1.0e4_dp * x(2) * x(3) - 1.0e7_dp * x(2)
    dx(3) = 1.0e7_dp * x(2)
  end function rhs_rates
end module test_stiff_problems
