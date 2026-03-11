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

#ifndef FMSOLVR_default_alloc_hpp
#define FMSOLVR_default_alloc_hpp

#include <memory>

#ifdef FMM_BOOST_POOL_ALLOCATOR
#include <boost/pool/pool_alloc.hpp>
#endif


namespace fmsolvr {

template <typename Tp>
struct default_allocator
{
#ifndef FMM_BOOST_POOL_ALLOCATOR
    using type = std::allocator<Tp>;
#else
    using type = boost::fast_pool_allocator<Tp>;
#endif
};

}  // namespace fmsolvr

#endif
// vim: et:ts=4:sw=4
