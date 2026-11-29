cmake_minimum_required(VERSION 3.20)
project(autopolar_cpp_formal VERSION 3.0.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

option(POLAR_SCL_BUILD_TESTS "Build tests" ON)
option(POLAR_SCL_BUILD_APPS "Build demo applications" ON)
option(POLAR_SCL_ENABLE_WARNINGS "Enable extra warnings" ON)

add_library(polar_scl
    src/rate1.cpp
    src/linear_trellis.cpp
    src/lab_linear.cpp
    src/lab_research.cpp
    src/lab_decoder.cpp
    src/special_nodes.cpp
    src/decoder.cpp
    src/construction.cpp
    src/rank_certificate.cpp
    src/frozen_prefix.cpp
    src/cached_scl.cpp
    src/crc_graph.cpp
    src/cost.cpp
    src/algorithm_ir.cpp
    src/materialize.cpp
    src/selector.cpp
    src/portfolio.cpp
    src/evaluator.cpp
    src/search.cpp
    src/portfolio_evaluator.cpp
    src/algorithm_search.cpp
    src/experiment.cpp
    src/sca_search.cpp
    src/stress.cpp
)

target_include_directories(polar_scl PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)

if(POLAR_SCL_ENABLE_WARNINGS)
    if(MSVC)
        target_compile_options(polar_scl PRIVATE /W4 /permissive-)
    else()
        target_compile_options(polar_scl PRIVATE -Wall -Wextra -Wpedantic -Wconversion -Wshadow)
    endif()
endif()

if(POLAR_SCL_BUILD_APPS)
    foreach(app IN ITEMS
        run_portfolio_demo
        run_rank_certificate
        run_cached_study
        run_crc_graph
        run_fer_sweep
        run_algorithm_search
        run_portfolio_frame_demo
        run_benchmark
        run_dataset_generator
        run_correctness_matrix
        run_sca_search
        run_paper_suite
        run_mass_dataset_generator
        run_stress_validation
        run_adversarial_fuzz
        run_binary_dataset_benchmark)
        add_executable(${app} apps/${app}.cpp)
        target_link_libraries(${app} PRIVATE polar_scl)
    endforeach()
    foreach(app IN ITEMS run_demo run_evolution run_frame_demo run_spc_study run_gpc_study run_gpc2_study run_algorithm_derivation)
        add_executable(${app} apps/lab_main.cpp)
        target_compile_definitions(${app} PRIVATE POLAR_LAB_COMMAND="${app}")
        target_link_libraries(${app} PRIVATE polar_scl)
    endforeach()
endif()

if(POLAR_SCL_BUILD_TESTS)
    enable_testing()
    foreach(test IN ITEMS
        test_ir
        test_rank_certificate
        test_cached_scl
        test_crc_graph
        test_rate1
        test_linear_trellis
        test_lab_migration
        test_decoder
        test_construction
        test_algorithm_ir
        test_portfolio
        test_search
        test_experiment
        test_baselines
        test_sca_search
        test_searched_portfolio
        test_special_nodes
        test_mass_data)
        add_executable(${test} tests/${test}.cpp)
        target_link_libraries(${test} PRIVATE polar_scl)
        target_include_directories(${test} PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/tests)
        add_test(NAME ${test} COMMAND ${test})
    endforeach()
endif()
