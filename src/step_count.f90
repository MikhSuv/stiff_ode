! Number of steps of a grid with a constant step.
module step_count
  use precision_mod, only: dp

  implicit none
  private

  public :: number_of_steps

contains
  ! Number of steps n of the grid t_i = i*h covering [0, t_end].
  !
  ! Arguments:
  !   t_end - end of the integration interval (non-negative);
  !   h     - constant step (positive).
  ! Result:
  !   n - number of steps.
  pure function number_of_steps(t_end, h) result(n)
    real(dp), intent(in) :: t_end, h
    integer :: n

    real(dp) :: ratio, tolerance

    ratio = t_end / h
    n = nint(ratio)

    tolerance = 8.0_dp * epsilon(1.0_dp) * max(t_end, h)
    if (abs(real(n, dp) * h - t_end) > tolerance) then
      n = floor(ratio)
    end if
  end function number_of_steps
end module
