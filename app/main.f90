program main
  use precision_mod
  use problem_conditions
  use rosenbrock
  use predictor_corrector
  use writeresult
  implicit none

  real(dp), allocatable :: x_rosen(:, :), x_precor(:, :)

  ! x(i, :) = X(t_i), t_i = i*h, for i = 0..n.
  x_rosen = solve_rosenbrock(f, x_0, h, t_end)
  call write_result("rosen.dat", x_rosen, h)

  x_precor = solve_adams_predictor_corrector(f, x_0, h, t_end, adams_order)
  call write_result("precor.dat", x_precor, h)

  deallocate(x_rosen, x_precor)
end program
