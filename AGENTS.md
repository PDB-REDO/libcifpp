# AGENTS.md

Guidance for coding agents working in the `libcifpp` repository.

## Project overview

`libcifpp` is a C++23 library for reading, writing, validating, and manipulating
mmCIF/PDB data. It is built with CMake and supports two library flavors:

- **Classic library**: `cifpp` / alias `cifpp::cifpp`, built from `src/**/*.cpp`
- **Module library**: `cifpp-module` / alias `cifpp::cifpp-module`, built from
  `src/**/*.cxx` with the module interface in `include/cif++/cifpp.cppm`

Both are built by default when the compiler supports C++23 modules. The option
`CIFPP_BUILD_CXX_MODULE` controls whether the module library is built.

## Build and test

Use Ninja. C++ modules rely on Ninja dependency scanning.

```bash
cmake -S . -B build -G Ninja
cmake --build build
ctest --test-dir build --output-on-failure
```

Useful configuration variants:

```bash
# Classic-only build (must still compile cleanly)
cmake -S . -B build-classic -G Ninja -DCIFPP_BUILD_CXX_MODULE=OFF
cmake --build build-classic
ctest --test-dir build-classic --output-on-failure
```

Common options:

- `CIFPP_BUILD_CXX_MODULE=ON|OFF`
- `BUILD_TESTING=ON|OFF`
- `BUILD_SHARED_LIBS=ON|OFF`
- `CIFPP_DOWNLOAD_CCD=ON|OFF` (keep `OFF` for local/offline work)
- `CIFPP_INSTALL_UPDATE_SCRIPT=ON|OFF`

Tests are in `test/` and use Catch2 3. Test data and dictionaries are also in
`test/`; `test/test-main.cpp` registers `--data-dir` and resource paths.

## Dual classic/module source convention

Every implementation file in `src/` (including `src/pdb/`) has a matching
`.cxx` module wrapper. When adding or moving an implementation file:

1. Keep the real implementation in `NAME.cpp`.
2. Create `NAME.cxx` containing:
   - the license header;
   - `module;`;
   - system/third-party includes needed by the implementation in the global
     module fragment;
   - `module cifpp;`;
   - `#include "NAME.cpp"`.
3. Guard the include section of `NAME.cpp` with:

```cpp
#if defined(CIFPP_CXX_MODULE)
# if not defined(CIFPP_BUILDING_MODULE)
#  error "CIF++ classic headers cannot be included directly when CIFPP_CXX_MODULE is defined; use 'import cifpp;' instead"
# endif
#else
// all includes
#endif
```

If the implementation needs local/internal headers, include them in the `.cxx`
after `module cifpp;` (and guard their include sections too if they include
project headers/standard library headers). Do not include `cif++/...` headers
in the global module fragment; they belong in the module purview so their
declarations attach to module `cifpp`.

The classic build must still work with `CIFPP_CXX_MODULE` undefined. Do not rely
on transitive includes from `cif++/cif++.hpp`; keep `.cpp` include lists
self-contained.

## Public headers and exports

Public headers live under `include/cif++/` (and `include/cif++.hpp` is a
deprecated forwarding header).

- Guard the include section of every public header with
  `#ifndef CIFPP_CXX_MODULE` / `#endif`. In module mode all required standard
  and dependency headers are supplied by `include/cif++/cifpp.cppm`'s global
  module fragment.
- Mark public namespace-scope declarations with `CIFPP_EXPORT`:
  - classes, structs, enums;
  - free functions, operators, templates, concepts;
  - public type aliases and namespace-scope variables;
  - forward declarations of exported entities must also be exported on their
    first declaration (Clang rejects exporting a redeclaration that previously
    had module linkage).
- Do not put `CIFPP_EXPORT` on class members; exporting the containing class is
  sufficient for C++ modules.
- Do not export declarations in `namespace std` specializations or private
  `detail` helpers unless an exported API requires them.
- For out-of-line friend functions (for example stream operators) declared
  inside an exported class, add a matching namespace-scope `CIFPP_EXPORT`
  declaration in the header.
- `CIFPP_API` and `CIFPP_INLINE` exist in `include/cif++/export.hpp` and
  `include/cif++/cifpp.cppm` for platform/Windows support but are not currently
  used broadly. Follow existing patterns before introducing them.
- Public header dependencies are intentionally trimmed in module mode; do not
  add unconditional includes in headers outside the `CIFPP_CXX_MODULE` guard.

Module interface include order matters for declarations; `include/cif++/cifpp.cppm`
lists headers in dependency order inside the module purview.

## Test conventions

Test sources in `test/*.cpp` conditionally import the module:

```cpp
#if CIFPP_CXX_MODULE
import cifpp;
#else
#include <cif++/cif++.hpp>
#endif
```

Keep standard-library includes needed by the test itself outside that block
(importing `cifpp` does not re-export standard library names such as
`std::cout` or `std::list`).

Tests should compile and pass in both classic and module configurations. Avoid
`#ifndef CIFPP_CXX_MODULE` around whole test cases unless unavoidable; if an
internal helper is needed by tests, expose/declare it properly rather than
dropping coverage in module mode.

## Code style and conventions

- Language standard: C++23.
- Formatting follows `.clang-format`; use tabs for indentation in existing code.
- License headers: BSD-2-Clause, NKI/AVL Netherlands Cancer Institute. New files
  should use the same SPDX identifier and copyright style as nearby files.
- Use `and`, `or`, `not` alternate operators as in existing code.
- Prefer `std::string_view`, `std::filesystem`, `std::format`, `std::println`
  (where used by neighboring files), and existing library helpers in
  `cif++/text.hpp` / `cif++/utilities.hpp`.
- Do not add non-standard dependencies without updating CMake and package
  configuration (`cmake/cifpp-config.cmake.in`) as needed.

## Generated and data files

- `src/revision.hpp` is generated by CMake and gitignored. Do not edit it.
- `src/symop_table_data.hpp` is generated when `CIFPP_RECREATE_SYMOP_DATA` is
  enabled; normally treat as generated data.
- `rsrc/*.dic` are runtime data dictionaries and are installed with the library.
- `docs/api/` is generated Doxygen output; do not hand-edit it.
- `build/` and other build directories are temporary and gitignored.

## CMake/package notes

- `cifpp::cifpp` and `cifpp::cifpp-module` are the consumer-facing aliases.
- Library target usage requirements and exported package metadata matter:
  verify changes with both in-tree tests and an installed-package consumer when
  touching CMake/export logic.
- `CIFPP_SHARE_DIR` is defined by the generated package config.
- Keep `cmake/cifpp-config.cmake.in` in sync with any new required or private
  dependency that affects consumers of static libraries or module interfaces.
- Examples live in `examples/` and are intended to be buildable against an
  installed package via `find_package(cifpp REQUIRED)`.

## Verification checklist before finishing

1. Build and run tests with modules enabled (default).
2. Build and run tests with `-DCIFPP_BUILD_CXX_MODULE=OFF` when changing shared
   code, headers, exports, or tests.
3. If you changed public headers/exports, verify a consumer can `import cifpp`
   (module build) and `#include <cif++/cif++.hpp>` (classic build).
4. If you changed CMake/install rules, stage-install to a temporary prefix and
   configure a small consumer against it.
5. Avoid leaving build artifacts, perf data, session logs, or generated files
   in tracked locations.
