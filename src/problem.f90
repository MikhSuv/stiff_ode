! Definition of the concrete Cauchy problem to be integrated.
!
! The system is the van der Pol oscillator written as a first-order system
! with x1 = x, x2 = dx/dt:
!
!   x1' = x2
!   x2' = kappa*(1 - x1^2)*x2 - x1
!
! integrated from t = 0 with a constant step h up to t_end.
module problem_conditions
  use precision_mod
  implicit none

  ! End of the integration interval
  real(dp), parameter :: t_end = 500.0_dp

  ! Initial state X(0)
  real(dp), parameter :: x_0(*) = [2.0_dp, 0.0_dp]

  ! Constant integration step.
  real(dp), parameter :: h = 1.0e-3_dp

  ! Order n of both Adams methods of the predictor-corrector method.
  integer, parameter :: adams_order = 4

  ! Parameter kappa of the oscillator. The larger it is, the stiffer the
  ! system and the sharper the jumps of the limit cycle.
  real(dp), parameter :: kappa = 100.0_dp

contains
  ! Right-hand side f(t, X) of the system.
  !
  ! Arguments:
  !   t - current time;
  !   x - state vector.
  ! Result:
  !   y - derivative dX/dt of the same size as x.
  pure function f(t, x) result(y)
    real(dp), intent(in) :: t
    real(dp), intent(in) :: x(:)
    real(dp) :: y(size(x))

    y(1) = x(2)
    y(2) = kappa * (1.0_dp - x(1) * x(1)) * x(2) - x(1)
  end function f
end module problem_conditions
