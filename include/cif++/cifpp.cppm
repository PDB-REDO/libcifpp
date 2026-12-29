// SPDX-FileCopyrightText: NKI/AVL, Netherlands Cancer Institute 2026
// SPDX-License-Identifier: BSD-2-Clause

module;

// NOLINTBEGIN
#include <Eigen/Eigen>
// NOLINTEND

#define PCRE2_CODE_UNIT_WIDTH 8

#include <algorithm>
#include <array>
#include <atomic>
#include <cassert>
#include <cctype>
#include <charconv>
#include <chrono>
#include <cmath>
#include <compare>
#include <complex>
#include <condition_variable>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <deque>
#include <exception>
#include <filesystem>
#include <format>
#include <fstream>
#include <functional>
#include <initializer_list>
#include <iomanip>
#include <iostream>
#include <istream>
#include <iterator>
#include <limits>
#include <list>
#include <map>
#include <memory>
#include <mutex>
#include <numbers>
#include <numeric>
#include <optional>
#include <ostream>
#include <pcre2.h>
#include <random>
#include <ranges>
#include <regex>
#include <set>
#include <shared_mutex>
#include <span>
#include <sqlite3.h>
#include <sstream>
#include <stack>
#include <stdexcept>
#include <stop_token>
#include <string>
#include <string_view>
#include <system_error>
#include <thread>
#include <tuple>
#include <typeinfo>
#include <unordered_map>
#include <utility>
#include <valarray>
#include <vector>

#if !defined(HAVE_LibLZMA)
# if defined(__has_include)
#  if __has_include(<lzma.h>)
#   define HAVE_LibLZMA 1
#  else
#   define HAVE_LibLZMA 0
#  endif
# else
#  define HAVE_LibLZMA 0
# endif
#endif

#include <zlib.h>
#if HAVE_LibLZMA
# include <lzma.h>
#endif

export module cifpp;

#define CIFPP_BUILDING_MODULE

#define CIFPP_EXPORT export
#define CIFPP_INLINE

#if defined(WIN32) and defined(CIFPP_SHARED_BUILD)
# define CIFPP_API __declspec(dllexport)
#else
# define CIFPP_API
#endif

// clang-format off
#include "cif++/atom_type.hpp"
#include "cif++/text.hpp"
#include "cif++/item.hpp"
#include "cif++/row.hpp"
#include "cif++/condition.hpp"
#include "cif++/iterator.hpp"
#include "cif++/category.hpp"
#include "cif++/cif++.hpp"
#include "cif++/point.hpp"
#include "cif++/compound.hpp"
#include "cif++/cql.hpp"
#include "cif++/datablock.hpp"
#include "cif++/dictionary_parser.hpp"
#include "cif++/utilities.hpp"
#include "cif++/file.hpp"
#include "cif++/format.hpp"
#include "cif++/matrix.hpp"
#include "cif++/model.hpp"
#include "cif++/parser.hpp"
#include "cif++/pdb.hpp"
#include "cif++/symmetry.hpp"
#include "cif++/validate.hpp"
#include "cif++/gzio.hpp"
// clang-format on
