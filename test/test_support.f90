! Minimal assertion helpers shared by the CTest test programs.
module test_support
  use precision_mod, only: dp
  implicit none
  private
  public :: assert_true, assert_close, assert_equal_int, assert_vector_close
  public :: max_error_1d, max_error_component, finish

  integer :: checks_run = 0
  integer :: checks_failed = 0

  abstract interface
    pure function scalar_function(t) result(y)
      import :: dp
      real(dp), intent(in) :: t
      real(dp) :: y
    end function scalar_function
  end interface

contains
  subroutine assert_true(condition, message)
    logical, intent(in) :: condition
    character(len=*), intent(in) :: message

    checks_run = checks_run + 1
    if (.not. condition) then
      checks_failed = checks_failed + 1
      write(*, '(a)') 'FAIL: ' // message
    end if
  end subroutine assert_true

  subroutine assert_close(actual, expected, tolerance, message)
    real(dp), intent(in) :: actual
    real(dp), intent(in) :: expected
    real(dp), intent(in) :: tolerance
    character(len=*), intent(in) :: message

    real(dp) :: scale

    scale = max(1.0_dp, abs(expected))
    call assert_true(abs(actual - expected) <= tolerance * scale, message)
  end subroutine assert_close

  subroutine assert_equal_int(actual, expected, message)
    integer, intent(in) :: actual
    integer, intent(in) :: expected
    character(len=*), intent(in) :: message

    call assert_true(actual == expected, message)
  end subroutine assert_equal_int

  subroutine assert_vector_close(actual, expected, tolerance, message)
    real(dp), intent(in) :: actual(:)
    real(dp), intent(in) :: expected(:)
    real(dp), intent(in) :: tolerance
    character(len=*), intent(in) :: message

    real(dp) :: scale

    call assert_equal_int(size(actual), size(expected), message // ' (size)')
    if (size(actual) == size(expected) .and. size(actual) > 0) then
      scale = max(1.0_dp, maxval(abs(expected)))
      call assert_true(maxval(abs(actual - expected)) <= tolerance * scale, message)
    end if
  end subroutine assert_vector_close

  function max_error_1d(x, h, exact) result(error)
    real(dp), intent(in) :: x(:, :)
    real(dp), intent(in) :: h
    procedure(scalar_function) :: exact
    real(dp) :: error

    integer :: i, n

    n = size(x, 1)
    error = 0.0_dp
    do i = 1, n
      error = max(error, abs(x(i, 1) - exact(real(i - 1, dp) * h)))
    end do
  end function max_error_1d

  function max_error_component(x, h, component, exact) result(error)
    real(dp), intent(in) :: x(:, :)
    real(dp), intent(in) :: h
    integer, intent(in) :: component
    procedure(scalar_function) :: exact
    real(dp) :: error

    integer :: i, n

    n = size(x, 1)
    error = 0.0_dp
    do i = 1, n
      error = max(error, abs(x(i, component) - exact(real(i - 1, dp) * h)))
    end do
  end function max_error_component

  subroutine finish()
    if (checks_failed > 0) then
      write(*, '(i0,a,i0,a)') checks_failed, ' of ', checks_run, ' checks failed'
      error stop 1
    end if

    write(*, '(i0,a)') checks_run, ' checks passed'
  end subroutine finish
end module test_support
