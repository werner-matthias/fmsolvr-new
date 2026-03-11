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
#ifndef _AnBe_FMM_write_qxyz_hpp_
#define _AnBe_FMM_write_qxyz_hpp_

#include "fmsolvr/util/envtools.hpp"

#include <iostream>
#include <fstream>
#include <iomanip>
#include <limits>
#include <cstdlib>


namespace fmsolvr {

template <typename Real>
struct write_qxyz_precision {
    static const unsigned precision = std::numeric_limits<Real>::max_digits10 + 1;
};

template <typename Real, typename VectorXyzs>
void write_qxyz(const char * f, const VectorXyzs & vx)
{
    try {
        std::ofstream out(f);
        if (out.fail())
            throw "ioerror";
        int precision = get_env_int("WRITE_QXYZ_PRECISION", write_qxyz_precision<Real>::precision);
        out << std::scientific << std::setprecision(precision);
        for (size_t i = 0; i < vx.size(); ++i) {
            out
                << vx[i].s()
                << "\t" << vx[i].x()
                << "\t" << vx[i].y()
                << "\t" << vx[i].z()
                << std::endl;
        }
    }
    catch (...)
    {
        std::cerr << "I/O error while writing output" << std::endl;
        exit(1);
    }
}

}  // namespace fmsolvr

#endif
// vim: et:ts=4:sw=4
