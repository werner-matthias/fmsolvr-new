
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


include(jsc/DetectTargetCPUArchitecture)


find_package(GTest REQUIRED)


fmsolvr_executable      (fmm-unittests SOURCES Dummy.cpp
                                               LinearAlgebra.cpp
                                               BoxID.cpp
                                               Complex.cpp
                                               TimeLine.cpp
                                               FakeStackedComplexTriangle.cpp
                                               operator_testdata_arbitrary.hpp
                                               l2l.cpp
                                               m2l.cpp
                                               m2m.cpp
                                               simd_real_testhelpers.hpp
                                               rotation_testhelpers.hpp
                                               rotation_testdata_arbitrary.hpp
                                               l2lp3.cpp
                                               m2lp3.cpp
                                               m2mp3.cpp
                                               rotation.cpp)

target_link_libraries   (fmm-unittests PRIVATE GTest::GTest
                                               GTest::Main)


jsc_detect_target_cpu_architecture(target_cpu_architecture)

if (target_cpu_architecture MATCHES "^x86$|^x86-64$")

    target_sources          (fmm-unittests PRIVATE intrinsics_x86.cpp)

    jsc_target_simd_isa_ext (fmm-unittests PRIVATE ${FMM_SIMD_ISA_EXT})

endif()
