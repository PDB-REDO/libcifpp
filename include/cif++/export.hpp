// SPDX-FileCopyrightText: NKI/AVL, Netherlands Cancer Institute 2026
// SPDX-License-Identifier: BSD-2-Clause

#pragma once

#include "cif++/module_guard.hpp"

#ifndef CIFPP_EXPORT
# define CIFPP_EXPORT
#endif

#ifndef CIFPP_INLINE
# define CIFPP_INLINE inline
#endif

#ifndef CIFPP_API
# if defined(_WIN32) && defined(CIFPP_SHARED_BUILD)
#  define CIFPP_API __declspec(dllexport)
# else
#  define CIFPP_API
# endif
#endif
