! Reference ODE problems with known analytical solutions.
module test_reference_problems
  use precision_mod, only: dp
  use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
  implicit none
  private
  public :: rhs_sin, exact_sin
  public :: rhs_cos, exact_cos
  public :: rhs_harmonic
  public :: rhs_exp, exact_exp
  public :: rhs_poly, exact_poly
  public :: rhs_decay, exact_decay, decay_rate
  public :: rhs_logistic, exact_logistic
  public :: rhs_zero

  ! Rate of the decay problem x' = -decay_rate*x. With h = 0.1 the product
  ! decay_rate*h = 2 lies outside the stability region of the fourth-order
  ! extrapolation Adams method and inside the one of the interpolation method.
  real(dp), parameter :: decay_rate = 20.0_dp

contains
  function rhs_sin(t, x) result(dx)
    real(dp), intent(in) :: t
    real(dp), intent(in) :: x(:)
    real(dp) :: dx(size(x))

    dx = cos(t)
  end function rhs_sin

  pure function exact_sin(t) result(y)
    real(dp), intent(in) :: t
    real(dp) :: y

    y = sin(t)
  end function exact_sin

  function rhs_cos(t, x) result(dx)
    real(dp), intent(in) :: t
    real(dp), intent(in) :: x(:)
    real(dp) :: dx(size(x))

    dx = -sin(t)
  end function rhs_cos

  pure function exact_cos(t) result(y)
    real(dp), intent(in) :: t
    real(dp) :: y

    y = cos(t)
  end function exact_cos

  function rhs_harmonic(t, x) result(dx)
    real(dp), intent(in) :: t
    real(dp), intent(in) :: x(:)
    real(dp) :: dx(size(x))

    dx(1) = x(2)
    dx(2) = -x(1)
  end function rhs_harmonic

  function rhs_exp(t, x) result(dx)
    real(dp), intent(in) :: t
    real(dp), intent(in) :: x(:)
    real(dp) :: dx(size(x))

    dx = x
  end function rhs_exp

  pure function exact_exp(t) result(y)
    real(dp), intent(in) :: t
    real(dp) :: y

    y = exp(t)
  end function exact_exp

  function rhs_poly(t, x) result(dx)
    real(dp), intent(in) :: t
    real(dp), intent(in) :: x(:)
    real(dp) :: dx(size(x))

    dx = t**3
  end function rhs_poly

  pure function exact_poly(t) result(y)
    real(dp), intent(in) :: t
    real(dp) :: y

    y = t**4 / 4.0_dp
  end function exact_poly

  function rhs_decay(t, x) result(dx)
    real(dp), intent(in) :: t
    real(dp), intent(in) :: x(:)
    real(dp) :: dx(size(x))

    dx = -decay_rate * x
  end function rhs_decay

  pure function exact_decay(t) result(y)
    real(dp), intent(in) :: t
    real(dp) :: y

    y = exp(-decay_rate * t)
  end function exact_decay

  ! Logistic equation x' = x*(1 - x) with x(0) = 0.5: x(t) = 1/(1 + exp(-t)).
  ! Unlike the other autonomous problems it is nonlinear, so its Jacobian
  ! matrix depends on x.
  function rhs_logistic(t, x) result(dx)
    real(dp), intent(in) :: t
    real(dp), intent(in) :: x(:)
    real(dp) :: dx(size(x))

    dx = x * (1.0_dp - x)
  end function rhs_logistic

  pure function exact_logistic(t) result(y)
    real(dp), intent(in) :: t
    real(dp) :: y

    y = 1.0_dp / (1.0_dp + exp(-t))
  end function exact_logistic

  function rhs_zero(t, x) result(dx)
    real(dp), intent(in) :: t
    real(dp), intent(in) :: x(:)
    real(dp) :: dx(size(x))

    dx = 0.0_dp
  end function rhs_zero
end module test_reference_problems
