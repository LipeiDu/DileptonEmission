cmake_minimum_required (VERSION 3.12)
project (DileptonEmission LANGUAGES CXX C)

set(libname "dilepton_emission")
set(exename "dilepton_emission.e")

# require C++11
set(CMAKE_CXX_STANDARD 11)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

find_package(HDF5 REQUIRED)
include_directories(${HDF5_INCLUDE_DIRS})

find_package(GSL REQUIRED)
include_directories(${GSL_INCLUDE_DIRS})
link_directories(${GSL_LIBRARY_DIRS})
find_package(OpenMP REQUIRED COMPONENTS CXX)

if ("${CMAKE_CXX_COMPILER_ID}" STREQUAL "GNU")
    if (CMAKE_CXX_COMPILER_VERSION VERSION_LESS 6.0)
        message(FATAL_ERROR "Insufficient gcc version")
    endif()
endif()

if ("${CMAKE_CXX_COMPILER_ID}" STREQUAL "AppleClang")
    message("Using AppleClang with OpenMP parallelization... ")
else ()
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} ${OpenMP_CXX_FLAGS}")
    set(CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS} ${OpenMP_EXE_LINKER_FLAGS}")
endif()

set (CMAKE_MODULE_PATH ${CMAKE_MODULE_PATH} "${CMAKE_HOME_DIRECTORY}")
set (CMAKE_INSTALL_PREFIX "${CMAKE_HOME_DIRECTORY}")
set (CMAKE_INSTALL_RPATH "${CMAKE_INSTALL_PREFIX}/lib")
message("prefix = " ${CMAKE_INSTALL_PREFIX})
message("rpath = " ${CMAKE_INSTALL_RPATH})

option (link_with_lib "Link executable with library" ON)

if ("${CMAKE_CXX_COMPILER_ID}" STREQUAL "GNU")
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -g -O3 -Wall -std=c++11 -fopenmp")
    set(CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS} -g -fopenmp")
elseif ("${CMAKE_CXX_COMPILER_ID}" STREQUAL "Clang")
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -g -O3 -Wall -std=c++11 -fopenmp=libomp")
    set(CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS} -g -fopenmp=libomp")
endif ()

add_subdirectory (src)

# Small generated MUSIC fixtures exercise the real executable without hydro data.
include(CTest)
if(BUILD_TESTING)
    find_package(Python3 3.9 QUIET COMPONENTS Interpreter)
    if(Python3_Interpreter_FOUND)
        add_test(NAME emission_executable_properties
            COMMAND "${Python3_EXECUTABLE}"
                "${CMAKE_CURRENT_SOURCE_DIR}/tests/test_emission_executable.py"
                --executable $<TARGET_FILE:${exename}>)
        set_tests_properties(emission_executable_properties PROPERTIES TIMEOUT 180)
        add_test(NAME emission_numerical_properties
            COMMAND "${Python3_EXECUTABLE}"
                "${CMAKE_CURRENT_SOURCE_DIR}/tests/test_numerical_properties.py"
                --executable $<TARGET_FILE:${exename}>)
        set_tests_properties(emission_numerical_properties PROPERTIES
            TIMEOUT 180 LABELS "numerical")
        add_executable(emission_rate_table_probe tests/rate_table_probe.cpp)
        target_include_directories(emission_rate_table_probe PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/src")
        target_link_libraries(emission_rate_table_probe PRIVATE ${libname})
        add_test(NAME emission_rate_tables
            COMMAND "${Python3_EXECUTABLE}"
                "${CMAKE_CURRENT_SOURCE_DIR}/tests/test_rate_tables.py"
                --probe $<TARGET_FILE:emission_rate_table_probe>)
        set_tests_properties(emission_rate_tables PROPERTIES TIMEOUT 180 LABELS "rates")
        add_test(NAME emission_input_validation
            COMMAND "${Python3_EXECUTABLE}"
                "${CMAKE_CURRENT_SOURCE_DIR}/tests/test_input_validation.py"
                --executable $<TARGET_FILE:${exename}>
                --probe $<TARGET_FILE:emission_rate_table_probe>)
        set_tests_properties(emission_input_validation PROPERTIES TIMEOUT 180 LABELS "input")
    else()
        message(WARNING "Python 3.9 or newer not found: executable tests unavailable")
    endif()
endif()
