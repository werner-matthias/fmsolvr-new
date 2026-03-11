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

#include <fmsolvr/simd/Vec.hpp>
#include <fmsolvr/util/macros.hpp>

#include <iostream>


template <typename T>
void test()
{
    typedef fmsolvr::Vec_traits<T> VT;
    typedef typename VT::scalar_type scalar_type;
    VT vt;

    T a = vt.zero();
    T b = vt.same(2);
    T c = vt.same(3);
    scalar_type * pa = reinterpret_cast<scalar_type *>(&a);
    for (int i = 0; i < VT::VecSize; ++i)
        pa[i] = i + 1;

    T d = (a + b) * c;
    T e = c - a;
    T f;
    f = vt.zero();
    e -= d / b;
    f += e;
    f *= a;

    std::cout << FMSOLVR_FUNCTION << std::endl;
    std::cout << "VecSize                 = " << VT::VecSize << std::endl;
    std::cout << "sizeof(T)               = " << sizeof(T) << std::endl;
    std::cout << "sizeof(VT::scalar_type) = " << sizeof(typename VT::scalar_type) << std::endl;
    std::cout << "sizeof(VT::vec_type)    = " << sizeof(typename VT::vec_type) << std::endl;

    std::cout << VT::VecSize << " * 3 = " << vt.sum(c) << std::endl;
    scalar_type * pd = reinterpret_cast<scalar_type *>(&d);
    for (int i = 0; i < VT::VecSize; ++i)
        std::cout << " " << pd[i];
    std::cout << std::endl;

    std::cout << vt.sum(f) << std::endl;
    std::cout << std::endl;
}

int main()
{
    test<int>();

    using nest0  = int;
    using nest1  = fmsolvr::SuperSIMD<nest0, 1>;
    using nest2  = fmsolvr::SuperSIMD<nest1, 1>;
    using nest3  = fmsolvr::SuperSIMD<nest2, 1>;
    using nest4  = fmsolvr::SuperSIMD<nest3, 1>;
    using nest5  = fmsolvr::SuperSIMD<nest4, 1>;
    using nest6  = fmsolvr::SuperSIMD<nest5, 1>;
    using nest7  = fmsolvr::SuperSIMD<nest6, 1>;
    using nest8  = fmsolvr::SuperSIMD<nest7, 1>;
    using nest9  = fmsolvr::SuperSIMD<nest8, 1>;
    using nest10 = fmsolvr::SuperSIMD<nest9, 1>;
    test<nest10>();

#ifdef FMSOLVR_HAVE_AVX
    using simd_float  = fmsolvr::simd_engine_avx<float>::type;
    using simd_double = fmsolvr::simd_engine_avx<double>::type;
    test<simd_float>();
    test<simd_double>();

    using susi1 = fmsolvr::SuperSIMD<simd_double, 1>;
    using susi2 = fmsolvr::SuperSIMD<simd_double, 2>;
    using susi3 = fmsolvr::SuperSIMD<simd_double, 3>;
    using susi4 = fmsolvr::SuperSIMD<simd_double, 4>;
    test<susi1>();
    test<susi2>();
    test<susi3>();
    test<susi4>();

    using susi22 = fmsolvr::SuperSIMD<susi2, 2>;
    test<susi22>();
#endif
}

// vim: et:ts=4:sw=4
