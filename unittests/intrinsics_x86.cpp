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
#include <gtest/gtest.h>

#if defined(__AVX__) || defined(__SSE__)
#include <immintrin.h>
#endif

#include <cstring>

#ifdef __SSE__
TEST(SIMDTestCase, SSE128float)
{
    const int byte_size = 4 * sizeof(float);

    const __m128 simd = { 7, 7, 7, 7 };

    const __m128 simd_set = _mm_set1_ps(7);

    ASSERT_EQ(0, std::memcmp(&simd, &simd_set, byte_size));
}
#endif

/*
 * Note that the _mm*_set_p?() intrinsics are confusing, the *last*
 * parameter is element 0, i.e. the %xmm? content in scalar (s?) context.

// Create the vector [A B C D].
//           element  3 2 1 0
__m256d _mm256_set_pd (double A, double B, double C, double D)
{ 
      return (__m256d){ D, C, B, A };
}

 */

#ifdef __AVX__
TEST(SIMDTestCase, AVX256double)
{
    const int byte_size = 4 * sizeof(double);

    alignas (__m256d)
    const double array[4] = { 1, 2, 3, 4 };
    const __m256d simd    = { 1, 2, 3, 4 };

    const __m256d simd_ptr_load = *reinterpret_cast<const __m256d *>(array);
    const __m256d simd_load     = _mm256_load_pd(array);
    const __m256d simd_set_ary  = _mm256_set_pd(array[3], array[2], array[1], array[0]);
    const __m256d simd_set      = _mm256_set_pd(1, 2, 3, 4);
    const __m256d simd_set_bw   = _mm256_set_pd(4, 3, 2, 1);
    const __m256d simd_setr     = _mm256_setr_pd(1, 2, 3, 4);

    ASSERT_EQ(0, std::memcmp(&simd, &simd_ptr_load, byte_size));
    ASSERT_EQ(0, std::memcmp(&simd, &simd_load,     byte_size));
    ASSERT_EQ(0, std::memcmp(&simd, &simd_set_ary,  byte_size));
    ASSERT_NE(0, std::memcmp(&simd, &simd_set,      byte_size));
    ASSERT_EQ(0, std::memcmp(&simd, &simd_set_bw,   byte_size));
    ASSERT_EQ(0, std::memcmp(&simd, &simd_setr,     byte_size));
}
#endif

// vim: et:ts=4:sw=4
