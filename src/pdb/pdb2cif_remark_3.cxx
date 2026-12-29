/*-
 * SPDX-License-Identifier: BSD-2-Clause
 *
 * Copyright (c) 2020 NKI/AVL, Netherlands Cancer Institute
 */

module;

#include <algorithm>
#include <cctype>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <initializer_list>
#include <iostream>
#include <limits>
#include <memory>
#include <optional>
#include <regex>
#include <string>
#include <utility>
#include <vector>

module cifpp;

// clang-format off
#include "pdb_record.hpp"
#include "pdb2cif_remark_3.hpp"
#include "pdb2cif_remark_3.cpp"
// clang-format on
