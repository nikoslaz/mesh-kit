cmake_minimum_required(VERSION 3.16)
project(meshkit LANGUAGES C CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# Library: the actual mesh code
add_library(meshkit
    src/mesh.cpp
    src/vtk_writer.cpp
    src/geometry.cpp
    src/delaunay.cpp
    src/quality.cpp
    src/smoothing.cpp
    src/smoothing3d.cpp
    src/mesh_io.cpp
    src/predicate.c
    src/domain.cpp
    src/refine.cpp
    src/topology.cpp
    src/delaunay3d.cpp
    src/refine3d.cpp
    src/stl.cpp
    src/volume.cpp
)
# OpenMP: on by default; without it the library builds serially (the pragmas are ignored).
option(MESHKIT_USE_OPENMP "Build with OpenMP" ON)
set(MESHKIT_HAS_OPENMP OFF)
if(MESHKIT_USE_OPENMP)
    find_package(OpenMP)
    if(OpenMP_CXX_FOUND)
        target_link_libraries(meshkit PUBLIC OpenMP::OpenMP_CXX)
        set(MESHKIT_HAS_OPENMP ON)
    else()
        message(WARNING "OpenMP not found: building serially. On macOS: brew install libomp, "
                        "then configure with -DOpenMP_ROOT=$(brew --prefix libomp)")
    endif()
endif()
if(NOT MESHKIT_HAS_OPENMP)
    target_compile_options(meshkit PUBLIC -Wno-unknown-pragmas)
endif()
# Shewchuk's predicates need every floating-point operation rounded separately: no fused
# multiply-add (-ffp-contract=off) and never -ffast-math. -w silences his old-style C.
set_source_files_properties(src/predicate.c PROPERTIES COMPILE_OPTIONS "-w;-ffp-contract=off")
target_include_directories(meshkit PUBLIC include)
target_compile_options(meshkit PRIVATE -Wall -Wextra -Wpedantic)

# Command-line program
add_executable(meshkit_cli apps/main.cpp)
target_link_libraries(meshkit_cli PRIVATE meshkit)
target_compile_options(meshkit_cli PRIVATE -Wall -Wextra -Wpedantic)

# STL -> tetrahedra: meshkit_stl input.stl output.vtk [spacing]
add_executable(meshkit_stl apps/stl_mesh.cpp)
target_link_libraries(meshkit_stl PRIVATE meshkit)
target_compile_options(meshkit_stl PRIVATE -Wall -Wextra -Wpedantic)

# Benchmark (use -DCMAKE_BUILD_TYPE=Release)
add_executable(meshkit_bench apps/bench.cpp)
target_link_libraries(meshkit_bench PRIVATE meshkit)

# OpenMP benchmarks (they set the thread count, so they need OpenMP)
if(MESHKIT_HAS_OPENMP)
    add_executable(meshkit_omp_bench apps/omp_bench.cpp)
    target_link_libraries(meshkit_omp_bench PRIVATE meshkit)

    # 2D smoothing: setup cost vs one smoothing pass
    add_executable(meshkit_smooth_split apps/smooth_split.cpp)
    target_link_libraries(meshkit_smooth_split PRIVATE meshkit)

    # STL -> tets: meshVolume time vs thread count
    add_executable(meshkit_volume_bench apps/volume_bench.cpp)
    target_link_libraries(meshkit_volume_bench PRIVATE meshkit)
endif()

# Tests:  cmake --build build && ctest --test-dir build
enable_testing()
foreach(t test_geometry test_delaunay test_io test_domain test_refine test_topology test_delaunay3d test_refine3d test_smoothing test_parallel test_quality3d test_stl)
    add_executable(${t} tests/${t}.cpp)
    target_link_libraries(${t} PRIVATE meshkit)
    add_test(NAME ${t} COMMAND ${t} WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})
endforeach()

# Qt GUI: -DMESHKIT_BUILD_GUI=ON
find_package(Qt6 REQUIRED COMPONENTS Widgets Concurrent)
option(MESHKIT_BUILD_GUI "Build the Qt GUI" OFF)
if(MESHKIT_BUILD_GUI)
    find_package(Qt6 REQUIRED COMPONENTS Widgets)
    qt_standard_project_setup()
    qt_add_executable(meshkit_gui apps/gui.cpp)
    target_link_libraries(meshkit_gui PRIVATE meshkit Qt6::Widgets)
endif() 
target_link_libraries(meshkit_gui PRIVATE meshkit Qt6::Widgets Qt6::Concurrent)