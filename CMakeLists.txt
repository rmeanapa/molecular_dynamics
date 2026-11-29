cmake_minimum_required(VERSION 3.20)

project(molecular_dynamics VERSION 0.1.0 LANGUAGES Fortran)

set(CMAKE_Fortran_MODULE_DIRECTORY "${CMAKE_BINARY_DIR}/modules")

option(MD_ENABLE_OPENMP "Enable OpenMP CPU parallelism" ON)

add_library(md_core
    src/md_kinds.f90
    src/md_box.f90
    src/md_random.f90
    src/md_topology.f90
    src/md_constraint_solver.f90
    src/md_force_field.f90
    src/md_neighbor_list.f90
    src/md_fft.f90
    src/md_pme.f90
    src/md_system.f90
    src/md_minimizer.f90
    src/md_thermal.f90
    src/md_barostat.f90
    src/md_constrained_dynamics.f90
    src/md_io.f90
    src/md_structure_io.f90
    src/md_driver.f90
)

if(MD_ENABLE_OPENMP)
    find_package(OpenMP COMPONENTS Fortran)
    if(OpenMP_Fortran_FOUND)
        target_link_libraries(md_core PUBLIC OpenMP::OpenMP_Fortran)
    endif()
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
    if(OpenMP_Fortran_FOUND)
        add_test(NAME md_tests_openmp COMMAND md_tests)
        set_tests_properties(md_tests_openmp PROPERTIES
            WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}"
            ENVIRONMENT "OMP_NUM_THREADS=4"
        )
    endif()
endif()
