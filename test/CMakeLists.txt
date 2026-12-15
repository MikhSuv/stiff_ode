add_library(stiff_test_support STATIC
  test_support.f90
  test_reference_problems.f90
  test_stiff_problems.f90
)

setup_library(stiff_test_support)
configure_ode_target(stiff_test_support)
target_link_libraries(stiff_test_support PUBLIC stiff_ode_solver)

function(add_ode_test name)
  add_executable(${name} ${name}.f90)
  target_link_libraries(${name} PRIVATE stiff_test_support)
  configure_ode_executable(${name})

  add_test(NAME ${name} COMMAND ${name})
  set_tests_properties(${name} PROPERTIES
    WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
    LABELS "unit"
  )
endfunction()

add_ode_test(test_rosenbrock)
add_ode_test(test_predictor_corrector)
add_ode_test(test_stiff)
