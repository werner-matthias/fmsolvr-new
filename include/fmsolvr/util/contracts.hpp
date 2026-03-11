/*
 * This file is part of FMSOLVR, a Fast Multipole Solver for MD.
 *
 * Copyright © 2020 Mateusz Zych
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

#ifndef FMSOLVR_UTIL_contracts_hpp
#define FMSOLVR_UTIL_contracts_hpp


#include <fmsolvr/util/macros.hpp>

#include <cstdio>
#include <cstdlib>


#if   defined(_MSC_VER)

    // [MSVC] - __assume
    // - https://docs.microsoft.com/en-us/cpp/intrinsics/assume
    #define FMSOLVR_ASSUME(condition) __assume(condition)

#elif defined(__clang__)

    // [Clang] - Language Extensions
    // - https://clang.llvm.org/docs/LanguageExtensions.html#builtin-assume
    #define FMSOLVR_ASSUME(condition) __builtin_assume(condition)

#elif defined(__GNUC__)

    // [GCC] - Other Built-in Functions
    // - https://gcc.gnu.org/onlinedocs/gcc/Other-Builtins.html
    #define FMSOLVR_ASSUME(condition) ((condition)                ? \
                                       static_cast<void>(nullptr) : \
                                       __builtin_unreachable())

#else
    static_assert(false, "Unsupported C++ compiler!");
#endif


namespace fmsolvr
{
    namespace detail
    {
        [[noreturn]] inline
        void check_fail (const char* file,     const int   line,
                         const char* function, const char* condition) noexcept
        {
            const
            auto chars_written = std::fprintf(stderr,
                                              "%s:%d: %s: Check '%s' failed!\n",
                                              file, line, function, condition);

            if (chars_written < 0)
            {
                // As a last resort, try printing short error message ...
                std::fputs("Check failed!\n", stderr);
            }

            std::abort();
        }
    }
}

#define FMSOLVR_CHECK(condition) ((condition)                ?            \
                                  static_cast<void>(nullptr) :            \
               ::fmsolvr::detail::check_fail(__FILE__, __LINE__,          \
                                             FMSOLVR_FUNCTION,            \
                                             FMSOLVR_STRINGIFY(condition)))


// [ISO C++] - Support for contract based programming in C++
// - http://www.open-std.org/jtc1/sc22/wg21/docs/papers/2018/p0542r5.html

// [ISO C++] - A Contract Design
// - http://www.open-std.org/jtc1/sc22/wg21/docs/papers/2016/p0380r1.pdf

#ifdef NDEBUG
    #define FMSOLVR_ASSERT(condition) FMSOLVR_ASSUME(condition)
#else
    #define FMSOLVR_ASSERT(condition) FMSOLVR_CHECK(condition)
#endif

#define FMSOLVR_EXPECTS(condition) FMSOLVR_ASSERT(condition)

#define FMSOLVR_ENSURES(condition) FMSOLVR_ASSERT(condition)


#endif
