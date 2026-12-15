! Predictor-corrector method for the Cauchy problem
!   dX/dt = f(t, X),  X(0) = x_0,
! with a constant step h.
! The predictor is the extrapolation Adams method of order n,
! the corrector is the interpolation Adams method of the same order.
!
! The equation of the corrector is solved by Newton's method started from
! the prediction, so the number of iterations is limited to a small value.
module predictor_corrector
  use precision_mod, only: dp
  use rhs_function_interface, only: ode_rhs
  use adams, only: solve_adams_implicit

  implicit none
  private

  public :: solve_adams_predictor_corrector

  ! Newton iteration in the corrector: recommended limit of iterations
  integer, parameter :: newton_max_iter = 10

contains
  ! Integrate the system from t = 0 to t_end by the predictor-corrector
  ! method based on the Adams methods of order n. The step is the one of
  ! the interpolation Adams method: Newton's method starts from the
  ! extrapolation step (predictor) and makes at most newton_max_iter
  ! iterations. The first n-1 steps are made by RK4 to start the methods.
  !
  ! Arguments:
  !   f     - right-hand side of the system;
  !   x_0   - initial state X(0);
  !   h     - constant integration step;
  !   t_end - end of the integration interval;
  !   n     - order of both Adams methods.
  ! Result:
  !   x - array of shape (0:m, size(x_0)); row i stores X(t_i), t_i = i*h.
  function solve_adams_predictor_corrector(f, x_0, h, t_end, n) result(x)
    procedure(ode_rhs) :: f
    real(dp), intent(in) :: x_0(:)
    real(dp), intent(in) :: h
    real(dp), intent(in) :: t_end
    integer, intent(in) :: n
    real(dp), allocatable :: x(:, :)

    x = solve_adams_implicit(f, x_0, h, t_end, n, newton_max_iter)
  end function solve_adams_predictor_corrector
end module predictor_corrector
