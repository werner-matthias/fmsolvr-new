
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


fmsolvr_executable         (bench_std_chrono    SOURCES bench_std_chrono.cc)


fmsolvr_executable         (bench_rdtscp        SOURCES bench_rdtscp.cc)


fmsolvr_executable         (bench_papi          SOURCES bench_papi.cc)


fmsolvr_executable         (cache-associativity SOURCES cache-associativity.cpp)


fmsolvr_executable         (microbench          SOURCES cubesum.hpp
                                                        triangle_accumulate.hpp
                                                        linear_accumulate.hpp
                                                        muladdmul.hpp
                                                        complex_mul_acc.hpp
                                                        microbench.cpp)

target_compile_definitions (microbench PRIVATE $<$<STREQUAL:${FMM_FLOATING_POINT_TYPE},float>:USE_FLOAT>
                                               $<$<STREQUAL:${FMM_FLOATING_POINT_TYPE},double>:USE_DOUBLE>
                                               $<$<STREQUAL:${FMM_FLOATING_POINT_TYPE},long_double>:USE_LONGDOUBLE>
                                               $<$<STREQUAL:${FMM_FLOATING_POINT_TYPE},float128>:USE_FLOAT128>)
