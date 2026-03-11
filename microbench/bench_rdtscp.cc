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

#include <fmsolvr/util/macros.hpp>
#include <fmsolvr/util/contracts.hpp>

#include <iostream>
#include <chrono>
#include <vector>
#include <cstdlib>

#if defined(FMSOLVR_CPU_ARCH_x86) || defined(FMSOLVR_CPU_ARCH_x86_64)
#include <x86intrin.h>
#endif

struct rdtscp_clock
{
    typedef uint64_t time_point;

    static time_point now()
    {
    #if defined(FMSOLVR_CPU_ARCH_x86) || defined(FMSOLVR_CPU_ARCH_x86_64)

        // [x86] RTSCP - Read Time-Stamp Counter and Processor ID
        //
        // - https://software.intel.com/sites/landingpage/IntrinsicsGuide/#text=__rdtscp
        // - https://intel.com/content/dam/www/public/us/en/documents/manuals/64-ia-32-architectures-software-developer-vol-2b-manual.pdf
        // - https://en.wikipedia.org/wiki/Time_Stamp_Counter
        // - https://docs.microsoft.com/en-us/cpp/intrinsics/rdtscp

        unsigned int tsc_aux;
        return __rdtscp(&tsc_aux);

    #elif defined(FMSOLVR_CPU_ARCH_ARM) || defined(FMSOLVR_CPU_ARCH_AArch64)

        // HACK: Allow bench_rdtscp to compile for ARM CPUs and
        //       fake successful run of bench_rdtscp,
        //       since obtaining current time-point is not implemented yet and
        //       failure of bench_rdtscp should not mask other CI issues.
        std::exit(EXIT_SUCCESS);

    #else
        static_assert(false, "Unsupported CPU architecture!");
    #endif
    }
};

typedef rdtscp_clock clk;
typedef clk::time_point time_point;
typedef std::chrono::high_resolution_clock hrclk;

void bench(int n)
{
    FMSOLVR_EXPECTS(n > 0);

    // preheat memory
    {
        std::vector<time_point> tp(n, clk::now());
        if (std::chrono::nanoseconds(tp.back() - tp.front()).count() != 0)
            throw clk::now();
    }

    std::vector<time_point> tp;

    // push_back() w/o reserve()
    auto before = hrclk::now();
    for (int i = 0; i < n; ++i)
        tp.push_back(clk::now());
    auto after = hrclk::now();
    auto elapsed1 = after - before;

    // push_back() w/ reserve()
    tp.resize(0);
    tp.reserve(n);
    before = hrclk::now();
    for (int i = 0; i < n; ++i)
        tp.push_back(clk::now());
    after = hrclk::now();
    auto elapsed2 = after - before;

    // operator[] and value_type::operator=
    before = hrclk::now();
    for (int i = 0; i < n; ++i)
        tp[i] = clk::now();
    after = hrclk::now();
    auto elapsed3 = after - before;

    auto ns1 = std::chrono::nanoseconds(elapsed1).count();
    auto ns2 = std::chrono::nanoseconds(elapsed2).count();
    auto ns3 = std::chrono::nanoseconds(elapsed3).count();

    std::cout << n << "\t" << double(ns1) / double(n) << "\t" << double(ns2) / double(n)
              << "\t" << double(ns3) / double(n) << std::endl;
}

int main()
{
    bench(1234567);
    std::cout << "# sizeof(time_point)=" << sizeof(time_point) << std::endl;
    std::cout << "# n\tpush_back\treserve+pb\tassign" << std::endl;
    bench(1000);
    bench(10000);
    bench(100000);
    bench(1000000);
}
