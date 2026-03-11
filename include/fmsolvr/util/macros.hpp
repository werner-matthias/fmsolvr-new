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

#ifndef FMSOLVR_UTIL_macros_hpp
#define FMSOLVR_UTIL_macros_hpp


// [GCC] - Stringizing
// - https://gcc.gnu.org/onlinedocs/cpp/Stringizing.html

// [MSVC] - Stringizing operator (#)
// - https://docs.microsoft.com/en-us/cpp/preprocessor/stringizing-operator-hash

#define FMSOLVR_STRINGIFY_IMPL(arg) #arg

#define FMSOLVR_STRINGIFY(arg) FMSOLVR_STRINGIFY_IMPL(arg)


#if   defined(_MSC_VER)

    // [MSVC] - Predefined macros
    // - https://docs.microsoft.com/en-us/cpp/preprocessor/predefined-macros
    #define FMSOLVR_FUNCTION __FUNCSIG__

#elif defined(__GNUC__)

    // [GCC] - Function Names as Strings
    // - https://gcc.gnu.org/onlinedocs/gcc/Function-Names.html
    #define FMSOLVR_FUNCTION __PRETTY_FUNCTION__

#else
    static_assert(false, "Unsupported C++ compiler!");
#endif


// Pre-defined C/C++ Compiler Macros - Architectures
// - https://sourceforge.net/p/predef/wiki/Architectures

// [Boost Library Documentation] - Boost.Predef
// - https://www.boost.org/doc/libs/release/libs/predef

#if   defined(__i386__) || defined(_M_IX86) || \
      defined(__i386  )

    #define FMSOLVR_CPU_ARCH_x86

#elif defined(__x86_64__) || defined(__amd64__) || defined(_M_AMD64) || \
      defined(__x86_64  ) || defined(__amd64  ) || defined(_M_X64  )

    #define FMSOLVR_CPU_ARCH_x86_64

#elif defined(__ia64__) || defined(_M_IA64) || \
      defined(__ia64  )

    #define FMSOLVR_CPU_ARCH_Itanium

#elif defined(__arm__) || defined(_M_ARM)

    #define FMSOLVR_CPU_ARCH_ARM

#elif defined(__aarch64__) || defined(_M_ARM64)

    #define FMSOLVR_CPU_ARCH_AArch64

#elif defined(__riscv)

    #define FMSOLVR_CPU_ARCH_RISC_V

#elif defined(__mips__) || defined(__mips) || defined(__MIPS__)

    #define FMSOLVR_CPU_ARCH_MIPS

#elif defined(__sparc__) || defined(__sparc)

    #define FMSOLVR_CPU_ARCH_SPARC

#elif defined(__powerpc  ) ||                           \
      defined(__POWERPC__) ||                           \
      defined(__powerpc__) || defined(__powerpc64__) || \
      defined(    __ppc__) || defined(    __ppc64__) || \
      defined(    __PPC__) || defined(    __PPC64__) || \
      defined(_ARCH_PPC  ) || defined(_ARCH_PPC64  )

    #define FMSOLVR_CPU_ARCH_PowerPC

#else
    static_assert(false, "Unknown CPU architecture!");
#endif

#endif
