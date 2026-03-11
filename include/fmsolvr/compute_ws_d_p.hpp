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

#ifndef FMSOLVR_compute_ws_d_p_HPP
#define FMSOLVR_compute_ws_d_p_HPP

#include "error_control.h"
#include "fmsolvr/math/ipowlog.hpp"

#include <cmath>
#include <vector>


namespace fmsolvr
{

inline double deltaEavg(int ws, int p)
{

    for (int i = 0; ErrorControlDeltaEAvg[i].p >= 0; ++i)
    {
        if (p == ErrorControlDeltaEAvg[i].p && ws == ErrorControlDeltaEAvg[i].ws)
        {
            return ErrorControlDeltaEAvg[i].val;
        }
    }
    return -1;
}

class Compute_ws_d_p
{
    typedef size_t size_type;

    size_type ws_, d_, p_;

    class FLOPS
    {
        size_type ws, d, p;
        double N;
        size_type d_min;
        double s1, s2;

        double f_m()
        {
            return (p == 0) ? 1 : (p == 1) ? 9 : (5 * p * p + 5 * p + 3);
        }

        double f_1()
        {
            return double(10 * p * p * p + 48 * p * p + 47 * p + 3) / 3.;
        }

        double f_2()
        {
            return 8 * p * p * p + 38 * p * p + 36 * p + 4;
        }

        double f_3()
        {
            return f_1();
        }

        double f_4x()
        {
            return (p == 0) ? 0 : (p == 1) ? 8 : (4 * p * p + 7 * p + 2);
        }

        double f_4dx()
        {
            return (p == 0) ? 0 : (p == 1) ? 2 : (3 * p * p + p + 4);
        }

        double f_4dy()
        {
            return (p == 0) ? 0 : (p == 1) ? 2 : (3 * p * p + p + 4);
        }

        double f_4dz()
        {
            return (p == 0) ? 0 : (2 * p * p + 2 * p - 2);
        }

        double f_4pot()
        {
            return 2 * p * p + 6 * p + 2;
        }

        double f_4()
        {
            return f_4x() + f_4dx() + f_4dy() + f_4dz() + f_4pot();
        }

        double f_rsqrt()
        {
            return 42;  // !!!
        }

        double f_5()
        {
            return f_rsqrt() + 29;
        }

        double n_m()
        {
            return N;
        }

        double n_1()
        {
            return 8. / 7. * (std::pow(8., d) - std::pow(8., d_min));
        }

        double n_2a(size_type d)
        {
            double d2 = std::pow(2., d);
            double d4 = std::pow(4., d);
            double d8 = std::pow(8., d);
            return 0.5 * (d4 * (d2 * (d8 - s2 * s2 * s2) + 3. * s1 * s2 * s2) -
                          s1 * s1 * (d2 * 3. * s2 - s1));
        }

        double n_2b(size_type d)
        {
            double d2 = std::pow(2., d);
            double d4 = std::pow(4., d);
            return 0.5 * (d4 * s2 * s2 * (7. * s2 * d2 - 45. * s1) +
                          3. * s1 * s1 * (31. * s2 * d2 - 21. * s1));
        }

        double n_2(size_type d)
        {
            return d == d_min ? n_2a(d) : n_2b(d);
        }

        double n_2()
        {
            return n_2(d);
        }

        double n_3()
        {
            return n_1();
        }

        double n_4()
        {
            return N;
        }

        double n_5aa()
        {
            return 0.5 * N * (N / std::pow(8., d) - 1.);
        }

        double n_5ab()
        {
            double d2 = std::pow(2., d);
            double d4 = std::pow(4., d);
            double N8d = N / std::pow(8., d);
            return 0.5 *
                   (d4 * (s2 * s2 * (s2 * d2 - 3. * s1) - d2) + s1 * s1 * (3. * s2 * d2 - s1)) *
                   N8d * N8d;
        }

    public:
        FLOPS(size_type ws, size_type d, size_type p, size_type N)
                : ws(ws), d(d), p(p), N(N), d_min(2), s1(ws * (ws + 1)), s2(2 * ws + 1)
        {
        }

        double n()
        {
            return n_m() * f_m() + n_1() * f_1() + n_2() * f_2() + n_3() * f_3() + n_4() * f_4() +
                   n_5aa() * f_5() + n_5ab() * f_5();
        }

        double nn()
        {
            return (N * (N - 1)) * f_5();
        }

        double deltaEupper(double Q_abs_avg, double dEavg)
        {
            double ops = 0.;
            for (size_type i = d_min; i <= d; ++i)
            {
                ops += std::pow(2., i) / std::pow(8, 2 * i) * n_2(i);
            }
            return N * N * Q_abs_avg * Q_abs_avg * dEavg * ops;
        }
    };

public:
    Compute_ws_d_p(size_type N, double Q_abs_avg, double deltaEabs) : ws_(1), d_(0), p_(0)
    {
        const size_type ws_min = 1;
        const size_type ws_max = 1;
        const size_type d_min = 2;
        const size_type d_max = std::max<size_type>(d_min, ilog8(N));
        const size_type p_min = 0;
        double flops_min = FLOPS(0, 0, 0, N).nn();  // N^2

        typedef std::pair<size_type, double> p_n_pair;
        std::vector<std::vector<p_n_pair>> table;
        table.resize(ws_max + 1);

        for (size_type ws = ws_min; ws <= ws_max; ++ws)
        {
            table[ws].resize(d_max + 1, p_n_pair(-1, -1));
            for (size_type d = d_min; d <= d_max; ++d)
            {
                for (size_type p = p_min;; ++p)
                {
                    double dEavg = deltaEavg(ws, p);
                    if (dEavg < 0.)
                    {
                        break;
                    }
                    FLOPS f(ws, d, p, N);
                    double deltaEupper = f.deltaEupper(Q_abs_avg, dEavg);

                    if (deltaEupper <= deltaEabs)
                    {
                        double flops = f.n();
                        table[ws][d] = p_n_pair(p, flops);
                        if (flops < flops_min)
                        {
                            flops_min = flops;
                            ws_ = ws;
                            d_ = d;
                            p_ = p;
                        }
                        break;
                    }
                }
            }
        }
    }
    size_type p()
    {
        return p_;
    }
    size_type d()
    {
        return d_;
    }
    size_type ws()
    {
        return ws_;
    }
};

}  // namespace fmsolvr

#endif
// vim: et:ts=4:sw=4
