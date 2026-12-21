cmake_minimum_required(VERSION 3.16)
project(numerical_solver LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
if(MSVC)
  add_compile_options(/W4)
elseif(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
  add_compile_options(-Wall -Wextra)
endif()

# Численное ядро: не читает TOML и не содержит main(). Его используют все CLI.
add_library(numerics STATIC
  src/diagnostics/TransportMetrics.cpp
  src/methods/TransportOperator.cpp
  src/problems/TransportProblem1D.cpp
  src/diagnostics/CrossMetrics.cpp
  src/integrators/CrossStepper.cpp
  src/integrators/CavityStepper.cpp
  src/problems/CrossProblem1D.cpp
  src/diagnostics/DensityMetrics.cpp
  src/problems/RiemannProblem1D.cpp
  src/methods/EulerFaceScheme.cpp
  src/methods/LimitReconstruction.cpp
  src/methods/HighOrderScheme.cpp
  src/methods/MacCormack.cpp
  src/methods/HopfOperator.cpp
  src/methods/FiniteVolume.cpp
  src/io/CsvResultWriter.cpp
  src/io/WaveCsvResultWriter.cpp
  src/models/EulerEquations.cpp
  src/methods/riemann/ExactEulerRiemannSolver.cpp
  src/methods/riemann/RoeRiemannSolver.cpp
  src/methods/riemann/OsherRiemannSolver.cpp
  src/methods/riemann/HllRiemannSolver.cpp
  src/methods/riemann/HllcRiemannSolver.cpp
)
target_include_directories(numerics PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_compile_features(numerics PUBLIC cxx_std_17)

if(MINGW AND CMAKE_CXX_COMPILER_ID STREQUAL "GNU" AND CMAKE_SIZEOF_VOID_P EQUAL 4)
  target_compile_options(numerics PUBLIC -msse2 -mfpmath=sse)
endif()

# Заголовок toml.hpp и парсер волновой конфигурации лежат в utils.
set(TOML_INCLUDE_DIR "${CMAKE_CURRENT_SOURCE_DIR}/../utils")

# Пользовательская библиотека сохраняется отдельно от газового приложения.
add_library(config-reader STATIC
  "${TOML_INCLUDE_DIR}/toml-processor.cpp"
  "${TOML_INCLUDE_DIR}/math-expression.cpp"
)
target_include_directories(config-reader PUBLIC "${TOML_INCLUDE_DIR}")
target_compile_features(config-reader PUBLIC cxx_std_17)

if(MINGW AND CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
  target_compile_options(config-reader PRIVATE "-Wa,-mbig-obj")
endif()

# Газовое приложение: связывает конфиг с точной и сеточной ветками ядра.
add_library(euler-app STATIC
  apps/solver-cli/config/EulerConfig.cpp
  apps/solver-cli/FiniteVolumeRun.cpp
  apps/solver-cli/RiemannFluxFactory.cpp
  apps/solver-cli/EulerRun.cpp
)
target_include_directories(euler-app PUBLIC apps/solver-cli "${TOML_INCLUDE_DIR}")
target_link_libraries(euler-app PUBLIC numerics)
add_executable(solver-cli apps/solver-cli/main.cpp)
target_link_libraries(solver-cli PRIVATE euler-app)

add_executable(wave-cli
  apps/wave-cli/main.cpp
  apps/wave-cli/WaveRun.cpp
)
target_link_libraries(wave-cli PRIVATE config-reader numerics)

add_executable(cavity-cli apps/cavity-cli/main.cpp)
target_include_directories(cavity-cli PRIVATE "${TOML_INCLUDE_DIR}")
target_link_libraries(cavity-cli PRIVATE numerics)

add_executable(cross-cli
  apps/cross-cli/main.cpp
  apps/cross-cli/CrossConfig.cpp
  apps/cross-cli/CrossRun.cpp
)
target_include_directories(cross-cli PRIVATE "${TOML_INCLUDE_DIR}")
target_link_libraries(cross-cli PRIVATE numerics)

add_executable(transport-cli
  apps/transport-cli/main.cpp
  apps/transport-cli/config/TransportConfig.cpp
  apps/transport-cli/TransportRun.cpp
)
target_include_directories(transport-cli PRIVATE "${TOML_INCLUDE_DIR}")
target_link_libraries(transport-cli PRIVATE numerics)

foreach(target euler-app transport-cli cross-cli)
  target_compile_definitions(${target} PRIVATE
    SOLVER_BUILD_TYPE="$<CONFIG>"
    SOLVER_COMPILER="${CMAKE_CXX_COMPILER_ID} ${CMAKE_CXX_COMPILER_VERSION}"
  )
endforeach()

include(CTest)
if(BUILD_TESTING)
  # Каждый add_test запускает отдельный процесс. cli-toro-* проходит через
  # solver-cli, остальные C++ тесты вызывают нужные функции напрямую.
  add_executable(finite-volume-test tests/finite-volume-test.cpp)
  target_link_libraries(finite-volume-test PRIVATE euler-app)
  add_test(NAME finite-volume COMMAND finite-volume-test "${CMAKE_CURRENT_SOURCE_DIR}/../configs/toro_1.toml")

  add_executable(euler-config-test tests/euler-config-test.cpp)
  target_link_libraries(euler-config-test PRIVATE euler-app)
  add_test(NAME euler-config COMMAND euler-config-test
    "${CMAKE_CURRENT_SOURCE_DIR}/../configs" "${CMAKE_CURRENT_BINARY_DIR}/config-test-results")

  add_executable(check-euler-output tests/check-euler-output.cpp)
  target_link_libraries(check-euler-output PRIVATE euler-app)
  foreach(case RANGE 1 5)
    add_test(NAME cli-toro-${case} COMMAND ${CMAKE_COMMAND}
      "-DCLI=$<TARGET_FILE:solver-cli>" "-DCHECKER=$<TARGET_FILE:check-euler-output>"
      "-DCONFIG=${CMAKE_CURRENT_SOURCE_DIR}/../configs/toro_${case}.toml"
      "-DOUTPUT=${CMAKE_CURRENT_BINARY_DIR}/cli-test-results/toro_${case}"
      -P "${CMAKE_CURRENT_SOURCE_DIR}/tests/cli-test.cmake")
  endforeach()

  add_executable(transport-test tests/transport-test.cpp)
  target_link_libraries(transport-test PRIVATE numerics)
  add_test(NAME transport COMMAND transport-test)

  add_executable(limit-reconstruction-test tests/limit-reconstruction-test.cpp)
  target_link_libraries(limit-reconstruction-test PRIVATE numerics)
  add_test(NAME limit-reconstruction COMMAND limit-reconstruction-test)

  add_executable(high-order-test tests/high-order-test.cpp)
  target_link_libraries(high-order-test PRIVATE numerics)
  add_test(NAME high-order COMMAND high-order-test)

  add_executable(cavity-test tests/cavity-test.cpp)
  target_link_libraries(cavity-test PRIVATE numerics)
  add_test(NAME cavity COMMAND cavity-test)

  add_executable(cross-test tests/cross-test.cpp)
  target_link_libraries(cross-test PRIVATE numerics)
  add_test(NAME cross COMMAND cross-test)

  add_executable(core-test tests/core-test.cpp)
  target_link_libraries(core-test PRIVATE numerics)
  add_test(NAME core COMMAND core-test)

  add_executable(solver-test tests/solver-test.cpp)
  target_link_libraries(solver-test PRIVATE numerics)
  add_test(NAME solver COMMAND solver-test)

  add_executable(riemann-test tests/riemann-test.cpp)
  target_link_libraries(riemann-test PRIVATE euler-app)
  target_compile_definitions(riemann-test PRIVATE
    TORO_CONFIG_DIR="${CMAKE_CURRENT_SOURCE_DIR}/../configs"
    TORO_OUTPUT_DIR="${CMAKE_CURRENT_BINARY_DIR}/toro-results")
  add_test(NAME riemann COMMAND riemann-test)

  add_executable(roe-test tests/roe-test.cpp)
  target_link_libraries(roe-test PRIVATE numerics)
  add_test(NAME roe COMMAND roe-test)

  add_executable(osher-test tests/osher-test.cpp)
  target_link_libraries(osher-test PRIVATE numerics)
  add_test(NAME osher COMMAND osher-test)

  add_executable(hll-test tests/hll-test.cpp)
  target_link_libraries(hll-test PRIVATE numerics)
  add_test(NAME hll COMMAND hll-test)

  add_executable(hllc-test tests/hllc-test.cpp)
  target_link_libraries(hllc-test PRIVATE numerics)
  add_test(NAME hllc COMMAND hllc-test)

  find_package(Python3 COMPONENTS Interpreter QUIET)
  if(Python3_Interpreter_FOUND)
    add_test(NAME cli-transport COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/tests/transport-cli-test.py" $<TARGET_FILE:transport-cli>
      "${CMAKE_CURRENT_SOURCE_DIR}/../configs/zachet/linear")
    add_test(NAME cli-cavity COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/tests/cavity-cli-test.py" $<TARGET_FILE:cavity-cli>
      "${CMAKE_CURRENT_SOURCE_DIR}/../configs/cavity.toml")
    add_test(NAME cli-cross COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/tests/cross-cli-test.py" $<TARGET_FILE:cross-cli>
      "${CMAKE_CURRENT_SOURCE_DIR}/../configs/zachet/cross")
    if(Python3_VERSION VERSION_GREATER_EQUAL "3.11")
      add_test(NAME roe-grid COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_CURRENT_SOURCE_DIR}/tests/roe-grid-test.py" $<TARGET_FILE:solver-cli>)
    endif()
    add_test(NAME cli-grid-schemes COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/tests/grid-cli-test.py" $<TARGET_FILE:solver-cli>
      "${CMAKE_CURRENT_SOURCE_DIR}/../configs/sod_fv.toml")
    add_custom_target(toro-plots
      COMMAND $<TARGET_FILE:riemann-test>
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/../plot_toro.py"
              "${CMAKE_CURRENT_BINARY_DIR}/toro-results"
      DEPENDS riemann-test
      COMMENT "Five exact Toro tests, figures and report"
      VERBATIM)
  endif()

  add_executable(config-reader-test "${TOML_INCLUDE_DIR}/tests/toml-processor-test.cpp")
  target_link_libraries(config-reader-test PRIVATE config-reader)
  add_test(NAME config-reader COMMAND config-reader-test)
  set_tests_properties(config-reader PROPERTIES WORKING_DIRECTORY "${TOML_INCLUDE_DIR}")

  add_executable(wave-test tests/wave-test.cpp apps/wave-cli/WaveRun.cpp)
  target_include_directories(wave-test PRIVATE apps/wave-cli)
  target_link_libraries(wave-test PRIVATE config-reader numerics)
  add_test(NAME wave COMMAND wave-test
    "${CMAKE_CURRENT_SOURCE_DIR}/../configs/wave_1d.toml"
    "${CMAKE_CURRENT_BINARY_DIR}/wave-test-results")
endif()
