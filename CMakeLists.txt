cmake_minimum_required(VERSION 3.21)
project(cuh2_mex LANGUAGES C CXX Fortran)

option(CUH2_OCTAVE "Build for GNU Octave in place of MATLAB" OFF)

if(NOT EXISTS ${PROJECT_SOURCE_DIR}/src/fortran/CMakeLists.txt)
    message(FATAL_ERROR
        "src/fortran is empty, run: git submodule update --init")
endif()

if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release)
endif()

# The potential goes into the MEX file as static libraries, so MATLAB and
# Octave find it without a library path.
set(BUILD_SHARED_LIBS OFF)
set(CMAKE_POSITION_INDEPENDENT_CODE ON)
add_subdirectory(src/fortran)

# The parameters of the potential are default real constants in the source, so
# they would keep only 7 digits.
target_compile_options(fortcuh2 PRIVATE
    $<$<COMPILE_LANG_AND_ID:Fortran,GNU>:-fdefault-real-8;-fdefault-double-8>
)

enable_testing()
set(_paths "'${PROJECT_BINARY_DIR}', '${PROJECT_SOURCE_DIR}/tests'")
# A STOP in the potential ends the program with exit code 0, also in the middle
# of the tests, so they pass only when this line is printed after them.
set(_done "cuh2_mex: all tests ran")

if(CUH2_OCTAVE)
    find_program(MKOCTFILE mkoctfile REQUIRED)
    find_program(OCTAVE NAMES octave-cli octave REQUIRED)

    add_custom_command(
        OUTPUT ${PROJECT_BINARY_DIR}/cuh2_mex.mex
        COMMAND ${MKOCTFILE} --mex
            -o ${PROJECT_BINARY_DIR}/cuh2_mex.mex
            ${PROJECT_SOURCE_DIR}/src/cuh2_mex.c
            $<TARGET_FILE:fortcuh2>
            $<TARGET_FILE:vesin_fortran>
            $<TARGET_FILE:vesin_internal>
            -lgfortran -lstdc++
        DEPENDS src/cuh2_mex.c src/cuh2_mex.h fortcuh2
        VERBATIM
    )
    add_custom_target(cuh2_mex ALL DEPENDS ${PROJECT_BINARY_DIR}/cuh2_mex.mex)

    add_test(NAME cuh2_mex
        COMMAND ${OCTAVE} --no-init-file
            --eval "addpath(${_paths}); test_cuh2_mex; disp('${_done}')"
    )
else()
    find_package(Matlab REQUIRED COMPONENTS MX_LIBRARY MAIN_PROGRAM)

    matlab_add_mex(NAME cuh2_mex SRC src/cuh2_mex.c LINK_TO fortcuh2)

    # MATLAB comes with its own C++ library and refuses a MEX file that needs
    # the newer one of a recent compiler.
    target_link_options(cuh2_mex PRIVATE
        $<$<CXX_COMPILER_ID:GNU>:-static-libstdc++;-static-libgcc>
    )

    add_test(NAME cuh2_mex
        COMMAND ${Matlab_MAIN_PROGRAM} -batch
            "addpath(${_paths}); assertSuccess(runtests('test_cuh2_mex')); disp('${_done}')"
    )
endif()
set_tests_properties(cuh2_mex PROPERTIES PASS_REGULAR_EXPRESSION "${_done}")
