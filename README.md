[![github CI](https://github.com/pdb-redo/libcifpp/actions/workflows/cmake-multi-platform.yml/badge.svg)](https://github.com/pdb-redo/libcifpp/actions)
[![GitHub License](https://img.shields.io/github/license/pdb-redo/libcifpp)](https://github.com/pdb-redo/libcifpp/LICENSE)

# libcifpp

As the name implies, this library was originally written to work with mmCIF files
using C++ as programming language. The design of this library leans heavily on
the structure of CIF files. These files can be thought of as a text dump of a
relational databank with, often but not always, a very strict schema describing
the data. These schemas are called dictionaries.

Using information from the content of a mmCIF file and an optional schema,
libcifpp allows you to access the data in the file as a collection of datablock
each containing a collection of categories with rows of data. The categories can
be searched for data using queries written in regular C++ syntax. When a dictionary
was specified, inserted data is checked for validity. Likewise removal of data
may result in cascaded removal of linked data in other categories using
parent/child relationship information.

Since there were still many programs using the legacy PDB format at the time
development started, a layer was added that converts data to and from PDB format
into mmCIF format. This means you can manipulate PDB files as if they were
normal mmCIF files.

Apart from this basic functionality, libcifpp also offers code to help with
symmetry calculations, 3d manipulations and obtaining information from the CCD
[Chemical Component Dictionary](https://www.wwpdb.org/data/ccd).

## Documentation

The documentation can be found at [github.io](https://pdb-redo.github.io/libcifpp/)

## Synopsis

```cpp
// A simple program counting atoms with an OXT atom

#include <cstdlib>
#include <filesystem>
#include <iostream>

#include <cif++/cif++.hpp>

int main(int argc, char *argv[])
{
    if (argc != 2)
        exit(1);

    // Read file, can be PDB or mmCIF and can even be compressed with gzip.
    cif::file file = cif::pdb::read(argv[1]);

    if (file.empty())
    {
        std::cerr << "Empty file\n";
        exit(1);
    }

    // Take the first datablock in the file
    auto &db = file.front();

    // Use the atom_site category
    auto &atom_site = db["atom_site"];

    // Count the atoms with atom-id "OXT"
    auto n = atom_site.count(cif::key("label_atom_id") == "OXT");

    std::cout << "File contains " << atom_site.size() << " atoms of which "
              << n << (n == 1 ? " is" : " are") << " OXT\n"
              << "residues with an OXT are:\n";

    // Loop over all atoms with atom-id "OXT" and print out some info.
    // That info is extracted using structured binding in C++
    for (const auto &[asym, comp, seqnr] :
            atom_site.find<std::string, std::string, int>(
                cif::key("label_atom_id") == "OXT",
                "label_asym_id", "label_comp_id", "label_seq_id"))
    {
        std::cout << asym << ' ' << comp << ' ' << seqnr << '\n';
    }

    return 0;
}
```

## Installation

You might be able to use libcifpp from a package manager used by your
OS distribution. But most likely this package will be out-of-date.
Therefore it is recommended to build *libcifpp* from code. It is not
hard to do. But it is recommended to read the following instructions
carefully.

### Requirements

The code for this library was written in C++23. You therefore need a
recent compiler to build it. For development gcc >= 15 and clang >= 20
have been used as well as MSVC 2022. The C++ module library is only built
when the compiler is new enough to support C++23 modules.

You need [CMake](https://cmake.org) version 3.28 or newer. Building with
C++ modules requires the [Ninja](https://ninja-build.org/) generator.
You can also install the CMake GUI (for example `cmake-curses-gui` on
Debian) if you prefer to configure options interactively.

It is very useful to have [mrc](https://github.com/mhekkel/mrc) available.
However, this is only an option if you use Windows or an operating system
using the ELF executable format (i.e. Linux or FreeBSD). MRC is a resource
compiler that allows including data files into the executable making them
easier to install.

Libraries you may need to install beforehand are:

- [Eigen](https://eigen.tuxfamily.org/index.php?title=Main_Page), a
  library to do amongst others matrix calculations (optional, can be
  downloaded by CMake). This usually can be installed using your package
  manager; in Debian/Ubuntu it is called `libeigen3-dev`
- [zlib](https://github.com/madler/zlib), the development version of this
  library. On Debian/Ubuntu this is the package `zlib1g-dev`.
- [liblzma](https://tukaani.org/xz/), the LZMA compression library.
  On Debian/Ubuntu this is the package `liblzma-dev`.
- [pcre2](https://www.pcre.org/), the Perl Compatible Regular Expression
  library (optional; a bundled fallback is used when not found). On
  Debian/Ubuntu this is the package `libpcre2-dev`.
- [SQLite 3](https://www.sqlite.org/), used for CQL queries. On Debian/Ubuntu
  this is the package `libsqlite3-dev`.

### Building

First you need to download the code:

```console
git clone --recursive https://github.com/PDB-REDO/libcifpp.git
cd libcifpp
```

You should start by considering where to install libcifpp. If you have
sufficient permissions on your computer you perhaps should use the
default, but libcifpp can be configured to be installed anywhere,
including e.g. `$HOME/.local`.

To configure and build with Ninja:

```console
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release
cmake --build build
```

To install elsewhere, e.g. `$HOME/.local`:

```console
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_INSTALL_PREFIX=$HOME/.local
```

To configure interactively, for example with `ccmake`:

```console
ccmake -S . -B build -G Ninja -DCMAKE_INSTALL_PREFIX=$HOME/.local
```

After the first configure step you will see a list of settable options.
Some options need a bit more explanation:

- `CIFPP_BUILD_CXX_MODULE`

  Build the C++23 module library (`cifpp-module`) in addition to the classic
  library (`cifpp`). Defaults to `ON`; it is automatically disabled when the
  compiler or generator does not support C++23 modules.

- `BUILD_SHARED_LIBS`

  Build shared libraries instead of static libraries.

- `BUILD_TESTING`

  Build the test suite. Tests are enabled by default.

- `CIFPP_DATA_DIR`

  This directory will be used to store the installed dictionaries and
  optional CCD file.

- `CIFPP_DOWNLOAD_CCD`

  The CCD file is huge and perhaps you think you don't need it. In that case
  you can leave this `OFF`, but that will limit the use cases.

- `CIFPP_INSTALL_UPDATE_SCRIPT`

  The files in `CIFPP_DATA_DIR` quickly become out of date. On FreeBSD and
  Linux you can install a script that updates these files on a weekly basis.

- `CIFPP_ETC_DIR`

  The update script will only work if the file called `libcifpp.conf` in this
  directory contains an uncommented line with:

```console
update=true
```

- `CIFPP_CACHE_DIR`

  When you installed and enabled the update script, new files are written
  to this directory.

- `CIFPP_RECREATE_SYMOP_DATA`

  If you had CCP4 sourced into your environment, this option allows you to
  recreate the symop data file.

- `BUILD_FOR_CCP4`

  Build a special version of libcifpp to be installed in the CCP4
  environment.

After configuring, build and install with:

```console
cmake --build build
cmake --install build
```

If installation fails due to lack of permissions, you can try:

```console
sudo cmake --install build
```

Tests are created by default. To test the code:

```console
ctest --test-dir build --output-on-failure
```

## Using libcifpp

libcifpp installs both a classic header-based library and, when supported by
the compiler, a C++23 module library. Both are installed and selected in CMake
through the target you link against:

- `cifpp::cifpp`: classic library using headers
- `cifpp::cifpp-module`: C++23 module library using `import cifpp;`

When using the module library, the `CIFPP_CXX_MODULE` compile definition is
provided automatically by the target. A source file can support both builds
conditionally:

```cpp
#if CIFPP_CXX_MODULE
import cifpp;
#else
#include <cif++/cif++.hpp>
#endif
```

Do not include the classic headers directly in a translation unit where
`CIFPP_CXX_MODULE` is defined; import the `cifpp` module instead.

```cmake
find_package(cifpp REQUIRED)

# Classic header-based library
target_link_libraries(my-app PRIVATE cifpp::cifpp)

# Or the C++23 module library
target_link_libraries(my-app-module PRIVATE cifpp::cifpp-module)
```
