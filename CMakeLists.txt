cmake_minimum_required(VERSION 3.20)

project(molecular_dynamics VERSION 0.1.0 LANGUAGES Fortran)

set(CMAKE_Fortran_MODULE_DIRECTORY "${CMAKE_BINARY_DIR}/modules")

option(MD_ENABLE_OPENMP "Enable OpenMP CPU parallelism" ON)
option(MD_ENABLE_MLX "Enable the mlx-fortran reciprocal-space PME backend" OFF)

set(md_pme_mlx_source src/md_pme_mlx_disabled.f90)
if(MD_ENABLE_MLX)
    find_package(mlxf CONFIG REQUIRED)
    set(md_pme_mlx_source src/md_pme_mlx_enabled.f90)
endif()

add_library(md_core
    src/md_kinds.f90
    src/md_precision.f90
    src/md_box.f90
    src/md_random.f90
    src/md_topology.f90
    src/md_constraint_solver.f90
    src/md_force_field.f90
    src/md_neighbor_list.f90
    src/md_fft.f90
    ${md_pme_mlx_source}
    src/md_pme.f90
    src/md_system.f90
    src/md_minimizer.f90
    src/md_thermal.f90
    src/md_barostat.f90
    src/md_constrained_dynamics.f90
    src/md_io.f90
    src/md_structure_io.f90
    src/md_driver.f90
    src/md_runner.f90
)

if(MD_ENABLE_OPENMP)
    find_package(OpenMP COMPONENTS Fortran)
    if(OpenMP_Fortran_FOUND)
        target_link_libraries(md_core PUBLIC OpenMP::OpenMP_Fortran)
    endif()
endif()

if(MD_ENABLE_MLX)
    target_link_libraries(md_core PUBLIC mlxf::mlxf)
    mlxf_check_lifetime(md_core)
endif()

set_target_properties(md_core PROPERTIES
    Fortran_STANDARD 2018
    Fortran_STANDARD_REQUIRED YES
)

if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
    target_compile_options(md_core PRIVATE
        -Wall
        -Wextra
        -Wimplicit-interface
        -Wconversion-extra
    )
endif()

add_executable(molecular_dynamics app/molecular_dynamics.f90)
target_link_libraries(molecular_dynamics PRIVATE md_core)
set_target_properties(molecular_dynamics PROPERTIES
    Fortran_STANDARD 2018
    Fortran_STANDARD_REQUIRED YES
)

add_executable(md_run app/md_run.f90)
target_link_libraries(md_run PRIVATE md_core)
set_target_properties(md_run PROPERTIES
    Fortran_STANDARD 2018
    Fortran_STANDARD_REQUIRED YES
)

if(MD_ENABLE_MLX)
    add_executable(md_mlx_probe app/md_mlx_probe.f90)
    target_link_libraries(md_mlx_probe PRIVATE md_core)
    set_target_properties(md_mlx_probe PROPERTIES
        Fortran_STANDARD 2018
        Fortran_STANDARD_REQUIRED YES
    )
    mlxf_check_lifetime(md_mlx_probe)
endif()

include(CTest)
if(BUILD_TESTING)
    add_executable(md_tests test/md_tests.f90)
    target_link_libraries(md_tests PRIVATE md_core)
    set_target_properties(md_tests PROPERTIES
        Fortran_STANDARD 2018
        Fortran_STANDARD_REQUIRED YES
    )
    add_test(NAME md_tests COMMAND md_tests)
    set_tests_properties(md_tests PROPERTIES
        WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}"
        ENVIRONMENT "OMP_NUM_THREADS=1"
    )
    add_test(NAME md_run_example COMMAND md_run "${CMAKE_SOURCE_DIR}/data/argon.run")
    set_tests_properties(md_run_example PROPERTIES
        WORKING_DIRECTORY "${CMAKE_BINARY_DIR}"
        ENVIRONMENT "OMP_NUM_THREADS=1"
    )
    if(OpenMP_Fortran_FOUND)
        add_test(NAME md_tests_openmp COMMAND md_tests)
        set_tests_properties(md_tests_openmp PROPERTIES
            WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}"
            ENVIRONMENT "OMP_NUM_THREADS=4"
        )
    endif()
    if(MD_ENABLE_MLX)
        add_test(NAME md_mlx_probe COMMAND md_mlx_probe)
        set_tests_properties(md_mlx_probe PROPERTIES
            ENVIRONMENT "OMP_NUM_THREADS=1;MLX_ENABLE_TF32=0"
        )
    endif()
endif()
