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
#ifndef _AnBe_FMM_MICROBENCH_complex_mul_acc_hpp_
#define _AnBe_FMM_MICROBENCH_complex_mul_acc_hpp_

#include "fmsolvr/simd/Vec.hpp"
#include "fmsolvr/misc/split_complex_mul_acc.hpp"

template <typename UpperTriangle, typename TValue, typename TScale>
__attribute__((flatten))
__attribute__((noinline))
void linear_complex_mul_acc(
        const TValue & value0,
        const TScale & scale0,
        UpperTriangle & triangle,
        const size_t p)
{
    static_cast<void>(value0);
    static_cast<void>(scale0);

    typedef typename UpperTriangle::value_type complex_type;
    typedef typename complex_type::value_type simd_type;
    typedef typename fmsolvr::Vec_traits<simd_type>::scalar_type scalar_type;
    fmsolvr::Vec_traits<simd_type> VT;
    const size_t s = VT.VecSize;
    size_t n = (((p + 1) * (p + 2)) / 2) * 2 * s;  // scalar elements
    n -= n % (4 * s);
    n /= 4;  // split into 4 areas: reA, imA, reB, imB
    n /= s;  // after division n is the number of SIMD-words to process

    scalar_type * base = reinterpret_cast<scalar_type *>(&triangle.upper(0, 0));

    scalar_type * pra = base;
    scalar_type * pia = pra + n;
    scalar_type * prb = pia + n;
    scalar_type * pib = prb + n;

    simd_type are = VT.zero();
    simd_type aim = VT.zero();

    fmsolvr::split_complex_mul_acc(are, aim, pra, pia, prb, pib, n);

    triangle.upper(0, 0) += complex_type(are, aim);
}

struct do_linear_complex_mul_acc
{
    template <typename Real4, typename Triangle>
    void operator () (
        const Real4 & xyzq,
        Triangle & triangle,
        const size_t p)
    {
        typedef typename Real4::value_type real_type;
        typedef typename Triangle::value_type complex_type;
        complexconst<complex_type> cc;
        real_type stuff = (xyzq.z() + xyzq.q()) * (xyzq.x() - xyzq.y());
        complex_type cmplx = cc.one() * xyzq.x() + cc.i() * xyzq.y();
        linear_complex_mul_acc(cmplx, stuff, triangle, p);
    }
};

#endif
// vim: et:ts=4:sw=4
