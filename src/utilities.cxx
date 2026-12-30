/*-
 * SPDX-License-Identifier: BSD-2-Clause
 *
 * Copyright (c) 2020 NKI/AVL, Netherlands Cancer Institute
 */

module;

#include "revision.hpp"

#include <atomic>
#include <cassert>
#include <chrono>
#include <cmath>
#include <condition_variable>
#include <cstddef>
#include <cstdlib>
#include <deque>
#include <exception>
#include <filesystem>
#include <format>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <iterator>
#include <map>
#include <memory>
#include <mutex>
#include <sstream>
#include <stdexcept>
#include <stop_token>
#include <string>
#include <system_error>
#include <thread>
#include <tuple>
#include <utility>

#if defined(_WIN32) or defined(__MINGW32__)
# include <windows.h>
# include <libloaderapi.h>
# include <wincon.h>
#else
# include <climits>
# include <sys/ioctl.h>
# include <termios.h>
# include <unistd.h>
#endif

module cifpp;

#include "utilities.cpp"
