
#
# This file is part of FMSOLVR, a Fast Multipole Solver for MD.
#
# Copyright © 2020 Mateusz Zych
#
# FMSOLVR is free software: you can redistribute it and/or modify
# it under the terms of the GNU Lesser General Public License
# as published by the Free Software Foundation, either version 2.1
# of the License, or (at your option) any later version.
#
# FMSOLVR is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU Lesser General Public License for more details.
#
# You should have received a copy of the GNU Lesser General Public
# License along with FMSOLVR.  If not, see
# <https://www.gnu.org/licenses/>.
#


cmake_minimum_required (VERSION 3.8)


include(jsc/Algorithms)

include(jsc/Warnings)

include(jsc/SIMD)


option(FMSOLVR_WITH_PAPI "Use PAPI in FMSolvr." OFF)

if (FMSOLVR_WITH_PAPI)

    find_package(PAPI REQUIRED)

endif()


option(FMSOLVR_USE_UPPER "Use UPPER or UPPERLOWER in FMSolvr." ON)


option(COULOMB_ENERGY    "Compute energy in Coulomb simulation."    ON)

option(COULOMB_POTENTIAL "Compute potential in Coulomb simulation." ON)


if (DEFINED  FMSOLVR_BUILD_ID)

    set(FMSOLVR_BUILD_ID "IGNORE" CACHE STRING
        "Build ID assigned by a Continuous-Integration system.")

    mark_as_advanced(FMSOLVR_BUILD_ID)

endif()


set(FMM_FLOATING_POINT_TYPE "double" CACHE STRING
    "C++ floating point type used for FMM computations in tests and benchmarks.")

set_property(CACHE FMM_FLOATING_POINT_TYPE PROPERTY STRINGS "float"
                                                           "double"
                                                      "long_double"
                                                         "float128")

if(FMM_FLOATING_POINT_TYPE STREQUAL "float128")

    find_package(GCCquadmath REQUIRED)

endif()


jsc_option_simd_isa_ext(FMM_SIMD_ISA_EXT "Use SIMD ISA extension for code generation."
                        "SSE"
                        "SSE2"
                        "AVX"
                        "AVX2"
                        "AVX-512F")


option(FMM_BOOST_POOL_ALLOCATOR "Use Boost pool_allocator in FMM tests." OFF)

if (FMM_BOOST_POOL_ALLOCATOR)

    # Boost.Pool supports move semantics since version 1.64.
    find_package(Boost 1.64 REQUIRED)

endif()


option(COULOMB_BOOST_THREADS "Use Boost threads in coulomb test." OFF)

if (COULOMB_BOOST_THREADS)

    find_package(Boost REQUIRED COMPONENTS thread)

endif()


option(COULOMB_OPENMP "Use OpenMP in coulomb test." OFF)

if (COULOMB_OPENMP)

    find_package(OpenMP REQUIRED)

endif()


option(COULOMB_POSIX_THREADS "Use POSIX threads in coulomb test." OFF)

if (COULOMB_POSIX_THREADS)

    set(THREADS_PREFER_PTHREAD_FLAG ON)

    find_package(Threads REQUIRED)

    if (NOT CMAKE_USE_PTHREADS_INIT)

        message(FATAL_ERROR "POSIX threads are required!")

    endif()

endif()


option(COULOMB_CXX_THREADS "Use C++ threads in coulomb test." OFF)

if (COULOMB_CXX_THREADS)

    set(THREADS_PREFER_PTHREAD_FLAG ON)

    find_package(Threads REQUIRED)

endif()


if(NOT CMAKE_CXX_COMPILER_ID MATCHES "^GNU$|^Clang$|^Intel$")

    message(FATAL_ERROR "C++ compiler ${CMAKE_CXX_COMPILER_ID} is not supported!")

endif()


if(NOT UNIX) # FMSolvr requires POSIX API.

    message(FATAL_ERROR "Only UNIX platforms are supported!")

endif()


add_library                  (fmsolvr INTERFACE)

target_compile_features      (fmsolvr INTERFACE cxx_std_11)

target_include_directories   (fmsolvr INTERFACE include
                                                helpers
                                                tables)

target_compile_definitions   (fmsolvr INTERFACE $<$<STREQUAL:${FMM_FLOATING_POINT_TYPE},float128>:HAVE_FLOAT128>)

target_link_libraries        (fmsolvr INTERFACE $<$<STREQUAL:${FMM_FLOATING_POINT_TYPE},float128>:GCC::quadmath>)

target_compile_definitions   (fmsolvr INTERFACE $<$<BOOL:${FMSOLVR_WITH_PAPI}>:WITH_PAPI>)

target_link_libraries        (fmsolvr INTERFACE $<$<BOOL:${FMSOLVR_WITH_PAPI}>:PAPI::PAPI>)

jsc_target_opt_cstring_macro (fmsolvr INTERFACE FMSOLVR_BUILD_ID)

target_compile_definitions   (fmsolvr INTERFACE COMPILER="${CMAKE_CXX_COMPILER_ID}"
                                                COMPILER_VERSION="${CMAKE_CXX_COMPILER_VERSION}")

jsc_target_simd_isa_ext      (fmsolvr INTERFACE ${FMM_SIMD_ISA_EXT})

target_compile_definitions   (fmsolvr INTERFACE $<$<BOOL:${FMSOLVR_USE_UPPER}>:USE_UPPER>)

target_compile_definitions   (fmsolvr INTERFACE $<$<CONFIG:DEBUG>:FORCE_VALIDATE_REQUIRE_LOWER>)


function(fmsolvr_executable  target)

    set(options           )
    set(args              )
    set(list_args  SOURCES)

    cmake_parse_arguments(PARSE_ARGV  1  arg
                          "${options}"  "${args}"  "${list_args}")

    if (DEFINED arg_UNPARSED_ARGUMENTS)

        message(FATAL_ERROR "Unparsed arguments are not empty!")

    endif()

    add_executable             (${target} "")

    target_compile_features    (${target} PRIVATE cxx_std_11)

    target_sources             (${target} PRIVATE ${arg_SOURCES})

    target_link_libraries      (${target} PRIVATE fmsolvr)

    jsc_target_apply_warnings  (${target} PRIVATE)

    if(CMAKE_CXX_COMPILER_ID MATCHES "^GNU$|^Clang$")

        target_compile_options (${target} PRIVATE -Wno-shadow
                                                  -Wno-conversion
                                                  -Wno-sign-conversion
                                                  -Wno-double-promotion
                         $<$<CXX_COMPILER_ID:GNU>:-Wno-unused-variable>
                       $<$<CXX_COMPILER_ID:Clang>:-Wno-unused-private-field>)

        # FIXME: Clang and GCC discard attributes aligned and may_alias
        #        for typedefs passed as template arguments,
        #        which causes huge numer of warnings, when x86 SIMD types
        #        are used in generic components and meta-functions.
        #
        #        - https://gcc.gnu.org/bugzilla/show_bug.cgi?id=97222
        #        - https://bugs.llvm.org/show_bug.cgi?id=47674
        #
        #        Ignoring compiler attributes is very dangerous,
        #        because can change semantics of the code!
        #
        target_compile_options (${target} PRIVATE
                         $<$<CXX_COMPILER_ID:GNU>:-Wno-ignored-attributes>)

    elseif(CMAKE_CXX_COMPILER_ID STREQUAL "Intel")

        target_compile_options (${target} PRIVATE -Wno-shadow
                                                  -Wno-ic-pointer
                                                  -Wno-pointer-arith
                                                  -Wno-strict-aliasing)

    else()

        message(FATAL_ERROR
                "C++ compiler ${CMAKE_CXX_COMPILER_ID} is not supported!")

    endif()

    set_target_properties      (${target} PROPERTIES CXX_STANDARD   11
                                                     CXX_EXTENSIONS OFF)

endfunction()


fmsolvr_executable         (la_test         SOURCES la_test.cpp)

fmsolvr_executable         (communicate-ff  SOURCES communicate-ff.cpp)

fmsolvr_executable         (compare_FxyzPhi SOURCES compare_FxyzPhi.cpp)

fmsolvr_executable         (test_susi       SOURCES test_susi.cpp)


add_library                (default-alloc INTERFACE)

target_compile_features    (default-alloc INTERFACE cxx_std_11)

target_compile_definitions (default-alloc INTERFACE $<$<BOOL:${FMM_BOOST_POOL_ALLOCATOR}>:FMM_BOOST_POOL_ALLOCATOR>)

target_link_libraries      (default-alloc INTERFACE $<$<BOOL:${FMM_BOOST_POOL_ALLOCATOR}>:Boost::boost>)


fmsolvr_executable         (rotationtest SOURCES rotationtest.bulk_ops.cpp
                                                 rotationtest.cpp)

target_compile_definitions (rotationtest PRIVATE $<$<STREQUAL:${FMM_FLOATING_POINT_TYPE},float>:USE_FLOAT>
                                                 $<$<STREQUAL:${FMM_FLOATING_POINT_TYPE},double>:USE_DOUBLE>
                                                 $<$<STREQUAL:${FMM_FLOATING_POINT_TYPE},long_double>:USE_LONGDOUBLE>
                                                 $<$<STREQUAL:${FMM_FLOATING_POINT_TYPE},float128>:USE_FLOAT128>)

target_link_libraries      (rotationtest PRIVATE default-alloc)


fmsolvr_executable         (operatortest SOURCES operatortest.cpp)

target_compile_definitions (operatortest PRIVATE $<$<STREQUAL:${FMM_FLOATING_POINT_TYPE},float>:USE_FLOAT>
                                                 $<$<STREQUAL:${FMM_FLOATING_POINT_TYPE},double>:USE_DOUBLE>
                                                 $<$<STREQUAL:${FMM_FLOATING_POINT_TYPE},long_double>:USE_LONGDOUBLE>
                                                 $<$<STREQUAL:${FMM_FLOATING_POINT_TYPE},float128>:USE_FLOAT128>)


fmsolvr_executable         (fmmtest SOURCES fmmtest.cpp)

target_compile_definitions (fmmtest PRIVATE $<$<STREQUAL:${FMM_FLOATING_POINT_TYPE},float>:USE_FLOAT>
                                            $<$<STREQUAL:${FMM_FLOATING_POINT_TYPE},double>:USE_DOUBLE>
                                            $<$<STREQUAL:${FMM_FLOATING_POINT_TYPE},long_double>:USE_LONGDOUBLE>
                                            $<$<STREQUAL:${FMM_FLOATING_POINT_TYPE},float128>:USE_FLOAT128>)

target_link_libraries      (fmmtest PRIVATE default-alloc)


fmsolvr_executable         (coulomb SOURCES coulomb.cc)

target_compile_definitions (coulomb PRIVATE $<$<BOOL:${COULOMB_ENERGY}>:COULOMB_ENERGY>
                                            $<$<BOOL:${COULOMB_POTENTIAL}>:COULOMB_POTENTIAL>)

target_compile_definitions (coulomb PRIVATE $<$<STREQUAL:${FMM_FLOATING_POINT_TYPE},float>:USE_FLOAT>
                                            $<$<STREQUAL:${FMM_FLOATING_POINT_TYPE},double>:USE_DOUBLE>
                                            $<$<STREQUAL:${FMM_FLOATING_POINT_TYPE},long_double>:USE_LONGDOUBLE>
                                            $<$<STREQUAL:${FMM_FLOATING_POINT_TYPE},float128>:USE_FLOAT128>)

jsc_target_simd_isa_ext    (coulomb PRIVATE ${FMM_SIMD_ISA_EXT})

target_compile_definitions (coulomb PRIVATE $<$<BOOL:${COULOMB_OPENMP}>:COULOMB_OPENMP>
                                            $<$<BOOL:${COULOMB_CXX_THREADS}>:COULOMB_CXX_THREADS>
                                            $<$<BOOL:${COULOMB_POSIX_THREADS}>:COULOMB_POSIX_THREADS>
                                            $<$<BOOL:${COULOMB_BOOST_THREADS}>:COULOMB_BOOST_THREADS>)

target_link_libraries      (coulomb PRIVATE $<$<BOOL:${COULOMB_OPENMP}>:OpenMP::OpenMP_CXX>
                                            $<$<BOOL:${COULOMB_CXX_THREADS}>:Threads::Threads>
                                            $<$<BOOL:${COULOMB_POSIX_THREADS}>:Threads::Threads>
                                            $<$<BOOL:${COULOMB_BOOST_THREADS}>:Boost::thread>)


add_subdirectory(unittests)

add_subdirectory(microbench)
