/*
 * This file is part of FMSOLVR, a Fast Multipole Solver for MD.
 *
 * Copyright © 2019 Andreas Beckmann
 *
 * FMSOLVR is free software: you can redistribute it and/or modify
 * it under the terms of the GNU Lesser General Public License
 * as published by the Free Software Foundation, either version 2.1
 * of the License, or (at your option) any later version.
 *
 * FMSOLVR is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU Lesser General Public License for more details.
 *
 * You should have received a copy of the GNU Lesser General Public
 * License along with FMSOLVR.  If not, see
 * <https://www.gnu.org/licenses/>.
 */

#ifndef FMSOLVR_HPP
#define FMSOLVR_HPP

// clang-format off
// FIXME: The fmsolvr/util/float128.hpp must be included before
//        C++ standard library headers <cmath>, <iostream> and <limits>!
#include "fmsolvr/util/float128.hpp"
#include "fmsolvr/compute_ws_d_p.hpp"
#include "fmsolvr/container/vector_permutation_adaptor.hpp"
#include "fmsolvr/distribute_particles.hpp"
#include "fmsolvr/sequential/pass12345.hpp"
#include "fmsolvr/types.hpp"
#include "fmsolvr/util/buildinfo.hpp"
// clang-format on

#endif
// vim: et:ts=4:sw=4
