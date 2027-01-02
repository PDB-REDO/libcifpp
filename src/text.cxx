/*-
 * SPDX-License-Identifier: BSD-2-Clause
 *
 * Copyright (c) 2020 NKI/AVL, Netherlands Cancer Institute
 */

module;

#include <algorithm>
#include <cassert>
#include <cctype>
#include <charconv>
#include <cstdint>
#include <stdexcept>
#include <vector>

#if defined(USE_FAST_FLOAT)
# include "fast_float/fast_float.h"
#endif

module cifpp;

#include "text.cpp"
