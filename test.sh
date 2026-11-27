#!/usr/bin/env bash
# Builds and runs every test suite in tests/.   Usage: ./test.sh
# Set BUILD_DIR to put the test binaries somewhere other than ./build.
cd "$(dirname "$0")" || exit 1

BUILD_DIR="${BUILD_DIR:-build}"
CXX="${CXX:-g++}"
CC="${CC:-gcc}"
# OMP_FLAGS: set to -fopenmp (Linux/GCC) to run the parallel loops with threads; empty = serial
FLAGS="-std=c++20 -Wall -Wextra -Wpedantic -Iinclude $OMP_FLAGS"
LIB_SRC=$(ls src/*.cpp)          # all library sources, so new files are picked up automatically

mkdir -p "$BUILD_DIR"
status=0

# Shewchuk's predicates are C: compile once to an object file, then link it.
# (-ffp-contract=off: the exact arithmetic breaks if the compiler fuses multiply-add)
$CC -w -ffp-contract=off -c src/predicate.c -o "$BUILD_DIR/predicate.o" || exit 1

for t in test_geometry test_delaunay test_io test_domain test_refine test_topology test_delaunay3d test_refine3d test_smoothing test_parallel test_quality3d test_stl; do
    echo "===== $t ====="
    if $CXX $FLAGS tests/$t.cpp $LIB_SRC "$BUILD_DIR/predicate.o" -o "$BUILD_DIR/$t"; then
        "$BUILD_DIR/$t" || status=1
    else
        echo "BUILD FAILED: $t"
        status=1
    fi
    echo
done

if [ $status -eq 0 ]; then echo "ALL TEST SUITES PASSED"; else echo "SOME TESTS FAILED"; fi
exit $status
