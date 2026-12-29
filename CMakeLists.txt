# SPDX-License-Identifier: BSD-2-Clause
# Copyright (c) 2021 NKI/AVL, Netherlands Cancer Institute

cmake_minimum_required(VERSION 3.28)

cmake_policy(SET CMP0135 NEW)

if(CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR AND NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
    set_property(CACHE CMAKE_BUILD_TYPE PROPERTY STRINGS "Debug" "Release" "MinSizeRel" "RelWithDebInfo")
endif()

# set the project name
project(
    libcifpp
    VERSION 10.1.0
    LANGUAGES CXX C)

list(PREPEND CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}/cmake")

include(CPM)
include(FindAtomic)
include(CMakePackageConfigHelpers)
include(GenerateExportHeader)
include(CTest)
include(ExternalProject)
include(FetchContent)
include(VersionString)

# When building with ninja-multiconfig, build both debug and release by default
if(CMAKE_GENERATOR STREQUAL "Ninja Multi-Config")
    set(CMAKE_CROSS_CONFIGS "Debug;Release")
    set(CMAKE_DEFAULT_CONFIGS "Debug;Release")
endif()


# Build documentation?
set(BUILD_DOCUMENTATION OFF CACHE BOOL "Build the documentation")

# Build examples?
set(BUILD_EXAMPLES ON CACHE BOOL "Build the example applications")

# Optionally build a version to be installed inside CCP4
set(BUILD_FOR_CCP4 OFF CACHE BOOL "Build a version to be installed in CCP4")

# Building shared libraries?
if(NOT (BUILD_FOR_CCP4 AND WIN32))
    set(BUILD_SHARED_LIBS OFF CACHE BOOL "Build a shared library instead of a static one")
endif()

if(PROJECT_IS_TOP_LEVEL AND NOT BUILD_FOR_CCP4)
    # Lots of code depend on the availability of the components.cif file
    set(CIFPP_DOWNLOAD_CCD ON CACHE BOOL "Download the CCD file components.cif during installation")

    # An optional cron script can be installed to keep the data files up-to-date
    if(UNIX AND NOT APPLE)
        set(CIFPP_INSTALL_UPDATE_SCRIPT ON CACHE BOOL "Install the script to update CCD and dictionary files")
    endif()
else()
    unset(CIFPP_DOWNLOAD_CCD)
    unset(CIFPP_INSTALL_UPDATE_SCRIPT)
endif()

# Optionally build libcifpp as a C++ 20 module library
option(CIFPP_BUILD_CXX_MODULE "Build the library as a C++ 20 module library" ON)

if(${CMAKE_SYSTEM_NAME} STREQUAL "Darwin")
    if(CIFPP_BUILD_CXX_MODULE AND NOT CMAKE_CXX_SCANDEP_SOURCE)
        message(WARNING "Building c++20 modules on macOS currently only works with llvm compilers installed by homebrew")
        set(CIFPP_BUILD_CXX_MODULE OFF)
    endif()
elseif("${CMAKE_CXX_COMPILER_ID}" STREQUAL "Clang")
    if(CIFPP_BUILD_CXX_MODULE AND CMAKE_CXX_COMPILER_VERSION VERSION_LESS 19)
        message(WARNING "Sorry, your compiler is too old, not building the module library")
        set(CIFPP_BUILD_CXX_MODULE OFF)
    endif()
    add_compile_options(-Wall -Wextra)
elseif("${CMAKE_CXX_COMPILER_ID}" STREQUAL "GNU")
    if(CIFPP_BUILD_CXX_MODULE AND CMAKE_CXX_COMPILER_VERSION VERSION_LESS 15)
        message(WARNING "Sorry, your compiler is too old, not building the module library")
        set(CIFPP_BUILD_CXX_MODULE OFF)
    endif()
    add_compile_options(-Wall -Wextra -Wno-unused-parameter -Wno-missing-field-initializers)
elseif(MSVC)
    add_compile_options(/W4)
    add_definitions(-DNOMINMAX)
endif()

# When CCP4 is sourced in the environment, we can recreate the symmetry
# operations table
if(EXISTS "$ENV{CCP4}/lib/data/syminfo.lib")
    set(CIFPP_RECREATE_SYMOP_DATA ON CACHE BOOL "Recreate SymOp data table in case it is out of date")
endif()

# CCP4 build
if(BUILD_FOR_CCP4)
    if("$ENV{CCP4}" STREQUAL "" OR NOT EXISTS $ENV{CCP4})
        message(FATAL_ERROR "cifpp: A CCP4 built was requested but CCP4 was not sourced")
    else()
        list(PREPEND CMAKE_MODULE_PATH "$ENV{CCP4}")
        list(PREPEND CMAKE_PREFIX_PATH "$ENV{CCP4}")
        set(CMAKE_INSTALL_PREFIX "$ENV{CCP4}")

        if(WIN32)
            set(BUILD_SHARED_LIBS ON)
        endif()
    endif()
endif()

# Now include the GNUInstallDirs module
include(GNUInstallDirs)

if(WIN32)
    if(${CMAKE_SYSTEM_VERSION} GREATER_EQUAL 10) # Windows 10
        add_definitions(-D _WIN32_WINNT=0x0A00)
    elseif(${CMAKE_SYSTEM_VERSION} EQUAL 6.3) # Windows 8.1
        add_definitions(-D _WIN32_WINNT=0x0603)
    elseif(${CMAKE_SYSTEM_VERSION} EQUAL 6.2) # Windows 8
        add_definitions(-D _WIN32_WINNT=0x0602)
    elseif(${CMAKE_SYSTEM_VERSION} EQUAL 6.1) # Windows 7
        add_definitions(-D _WIN32_WINNT=0x0601)
    elseif(${CMAKE_SYSTEM_VERSION} EQUAL 6.0) # Windows Vista
        add_definitions(-D _WIN32_WINNT=0x0600)
    else() # Windows XP (5.1)
        add_definitions(-D _WIN32_WINNT=0x0501)
    endif()

    # We do not want to write an export file for all our symbols...
    set(CMAKE_WINDOWS_EXPORT_ALL_SYMBOLS ON)
endif()

if(MSVC)
    # make msvc standards compliant...
    add_compile_options(/permissive- /bigobj)
    add_link_options(/NODEFAULTLIB:library)
endif()

# Libraries

# Using fast_float for float parsing, but only if needed
try_compile(STD_CHARCONV_COMPILING
    SOURCES ${CMAKE_CURRENT_SOURCE_DIR}/cmake/test-charconv.cpp
    CXX_STANDARD 23
    CXX_STANDARD_REQUIRED ON)

if(NOT STD_CHARCONV_COMPILING)
    message(NOTICE "libcifpp: Using fast_float for std::from_chars")
    CPMFindPackage(
        NAME FastFloat
        GIT_REPOSITORY "https://github.com/fastfloat/fast_float"
        GIT_TAG v8.0.2
        EXCLUDE_FROM_ALL YES)
endif()

find_package(Threads)

# gxrio uses compression libraries
if(MSVC)
    # Avoid linking the shared library of zlib
    # Search ZLIB_ROOT first if it is set.
    if(ZLIB_ROOT)
        set(_ZLIB_SEARCH_ROOT PATHS ${ZLIB_ROOT} NO_DEFAULT_PATH)
        list(APPEND _ZLIB_SEARCHES _ZLIB_SEARCH_ROOT)
    endif()

    # Normal search.
    set(_ZLIB_x86 "(x86)")
    set(_ZLIB_SEARCH_NORMAL
        PATHS "[HKEY_LOCAL_MACHINE\\SOFTWARE\\GnuWin32\\Zlib;InstallPath]"
        "$ENV{ProgramFiles}/zlib"
        "$ENV{ProgramFiles${_ZLIB_x86}}/zlib")
    unset(_ZLIB_x86)
    list(APPEND _ZLIB_SEARCHES _ZLIB_SEARCH_NORMAL)

    foreach(search ${_ZLIB_SEARCHES})
        find_library(ZLIB_LIBRARY NAMES zlibstatic NAMES_PER_DIR ${${search}} PATH_SUFFIXES lib)
    endforeach()
endif()

find_package(ZLIB REQUIRED)
find_package(LibLZMA)

if(NOT LibLZMA_FOUND)
    message(WARNING "Could not locate liblzma, building without")
endif()

find_package(SQLite3 REQUIRED)
# find_package(SQLite3 QUIET)
# if(SQLite3_FOUND)
#     if(TARGET SQLite3::SQLite3)
#         target_link_libraries(cifpp PUBLIC SQLite3::SQLite3)
#     elseif(TARGET SQLite::SQLite3)
#         target_link_libraries(cifpp PUBLIC SQLite::SQLite3)
#     endif()
#     set(SQLITE3_DEPENDENCY "find_dependency(SQLite3 REQUIRED)")
# else()
#     FetchContent_Populate(SQLite3
#         URL https://sqlite.org/2025/sqlite-amalgamation-3510100.zip
#         URL_HASH SHA3_256=856b52ffe7383d779bb86a0ed1ddc19c41b0e5751fa14ce6312f27534e629b64
#         EXCLUDE_FROM_ALL)

#     list(APPEND cifpp_sources $<BUILD_INTERFACE:${sqlite3_SOURCE_DIR}>/sqlite3.c)
#     target_include_directories(cifpp PRIVATE $<BUILD_INTERFACE:${sqlite3_SOURCE_DIR}>)
# endif()

include(FindPkgConfig)

if(PKG_CONFIG_FOUND)
    pkg_check_modules(PCRE2 IMPORTED_TARGET libpcre2-8)
endif()

if(NOT PCRE2_FOUND)
    add_subdirectory(pcre2-simple)
endif()

# Using Eigen3 is a bit of a thing. We don't want to build it completely since
# we only need a couple of header files. Nothing special. But often, eigen3 is
# already installed and then we prefer that.

find_package(Eigen3 3.4 QUIET)
if(NOT Eigen3_FOUND)
    # Eigen 5 keeps the Eigen3 package name, but rejects a 3.4 version request.
    find_package(Eigen3 5 QUIET)
endif()

if(Eigen3_FOUND AND TARGET Eigen3::Eigen)
    get_target_property(EIGEN_INCLUDE_DIR Eigen3::Eigen
        INTERFACE_INCLUDE_DIRECTORIES)
else()
    # Use ExternalProject since FetchContent always tries to install the result...
    ExternalProject_Add(my-eigen3
        URL https://gitlab.com/libeigen/eigen/-/archive/3.4.0/eigen-3.4.0.zip
        DOWNLOAD_EXTRACT_TIMESTAMP TRUE
        CONFIGURE_COMMAND ""
        BUILD_COMMAND ""
        INSTALL_COMMAND "")

    ExternalProject_Get_Property(my-eigen3 SOURCE_DIR)
    set(EIGEN_INCLUDE_DIR ${SOURCE_DIR})
endif()

# SymOp data table
if(CIFPP_RECREATE_SYMOP_DATA)
    # The tool to create the table
    add_executable(symop-map-generator
        "${CMAKE_CURRENT_SOURCE_DIR}/tools/symop-map-generator.cpp")

    target_compile_features(symop-map-generator PUBLIC cxx_std_23)

    add_custom_command(
        OUTPUT ${CMAKE_CURRENT_SOURCE_DIR}/src/symop_table_data.hpp
        COMMAND
        $<TARGET_FILE:symop-map-generator> $ENV{CLIBD}/syminfo.lib
        $ENV{CLIBD}/symop.lib ${CMAKE_CURRENT_SOURCE_DIR}/src/symop_table_data.hpp)

    add_custom_target(
        OUTPUT
        ${CMAKE_CURRENT_SOURCE_DIR}/src/symop_table_data.hpp
        DEPENDS symop-map-generator "$ENV{CLIBD}/syminfo.lib"
        "$ENV{CLIBD}/symop.lib")
endif()

# Create a revision file, containing the current git version info
write_version_header("${CMAKE_CURRENT_SOURCE_DIR}/src/" LIB_NAME "LibCIFPP")


# Installation directories
if(BUILD_FOR_CCP4)
    set(CIFPP_DATA_DIR
        "$ENV{CCP4}/share/libcifpp"
        CACHE PATH "Directory where dictionary and other static data is stored")
else()
    set(CIFPP_DATA_DIR
        "${CMAKE_INSTALL_FULL_DATADIR}/libcifpp"
        CACHE PATH "Directory where dictionary and other static data is stored")
endif()

# Where the CMake package files are installed
set(CIFPP_INSTALL_CMAKEDIR "${CMAKE_INSTALL_LIBDIR}/cmake/cifpp")
set(CIFPP_INSTALL_MODULEDIR "${CMAKE_INSTALL_LIBDIR}/cxx/miu")

# Install the data files in the configured data directory. Keep the default
# relative to the install prefix so DESTDIR and --prefix keep working.
if(NOT CIFPP_DATA_DIR OR CIFPP_DATA_DIR STREQUAL "${CMAKE_INSTALL_FULL_DATADIR}/libcifpp")
    set(CIFPP_DATA_INSTALL_DIR "${CMAKE_INSTALL_DATADIR}/libcifpp")
else()
    set(CIFPP_DATA_INSTALL_DIR "${CIFPP_DATA_DIR}")
endif()

if(NOT PROJECT_IS_TOP_LEVEL)
    set(CIFPP_SHARE_DIR ${CIFPP_DATA_DIR} PARENT_SCOPE)
endif()

if(UNIX AND NOT BUILD_FOR_CCP4)
    if("${CMAKE_INSTALL_PREFIX}" STREQUAL "/usr/local")
        set(CIFPP_CACHE_DIR
            "/var/cache/libcifpp"
            CACHE PATH "The directory where downloaded data files are stored")
    else()
        set(CIFPP_CACHE_DIR
            "${CMAKE_INSTALL_FULL_LOCALSTATEDIR}/cache/libcifpp"
            CACHE PATH "The directory where downloaded data files are stored")
    endif()

    set(CIFPP_ETC_DIR
        "${CMAKE_INSTALL_FULL_SYSCONFDIR}"
        CACHE PATH "The directory where the update configuration file is stored")
else()
    unset(CIFPP_CACHE_DIR)
endif()

# Sources
file(GLOB_RECURSE cifpp_headers CONFIGURE_DEPENDS include/*.hpp)
file(GLOB_RECURSE cifpp_modules CONFIGURE_DEPENDS include/*.cppm)

file(GLOB_RECURSE cifpp_cpp CONFIGURE_DEPENDS src/*.cpp)
file(GLOB_RECURSE cifpp_cxx CONFIGURE_DEPENDS src/*.cxx)

function(create_library CIFPP_LIB MODULE)

    if(${MODULE})
        add_library(${CIFPP_LIB} ${cifpp_cxx})
        if(WIN32)
            target_compile_definitions(${CIFPP_LIB} PRIVATE CIFPP_SHARED_BUILD)
            set_target_properties(${CIFPP_LIB} PROPERTIES WINDOWS_EXPORT_ALL_SYMBOLS ON)
        endif()

        target_compile_definitions(${CIFPP_LIB} PUBLIC CIFPP_CXX_MODULE)

        if(CMAKE_CXX_MODULE_STD)
            target_compile_definitions(${CIFPP_LIB} PUBLIC USE_MODULE_STD)
        endif()
    else()
        add_library(${CIFPP_LIB} ${cifpp_cpp})
    endif()
    add_library(cifpp::${CIFPP_LIB} ALIAS ${CIFPP_LIB})

    target_compile_features(${CIFPP_LIB} PUBLIC cxx_std_23)

    if(BUILD_SHARED_LIBS AND WIN32)
        target_compile_definitions(zeem PRIVATE ZEEM_SHARED_BUILD)
        set_target_properties(zeem PROPERTIES WINDOWS_EXPORT_ALL_SYMBOLS ON)
    endif()

    if(TARGET my-eigen3)
        add_dependencies(${CIFPP_LIB} my-eigen3)
    endif()

    if(${MODULE})
        target_sources(${CIFPP_LIB}
            PRIVATE
            ${CMAKE_CURRENT_SOURCE_DIR}/src/symop_table_data.hpp
            PUBLIC
            FILE_SET cifpp_module TYPE CXX_MODULES
            BASE_DIRS include
            FILES ${cifpp_modules})
    else()
        target_sources(${CIFPP_LIB}
            PRIVATE
            ${CMAKE_CURRENT_SOURCE_DIR}/src/symop_table_data.hpp
            PUBLIC
            FILE_SET cifpp_classic TYPE HEADERS
            BASE_DIRS include
            FILES ${cifpp_headers})
    endif()

    if(MSVC)
        target_compile_definitions(${CIFPP_LIB} PUBLIC NOMINMAX=1)
    endif()

    set_target_properties(${CIFPP_LIB} PROPERTIES POSITION_INDEPENDENT_CODE ON)

    target_include_directories(
        ${CIFPP_LIB}
        PUBLIC "$<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>"
        "$<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>"
        PRIVATE "${EIGEN_INCLUDE_DIR}")

    target_link_libraries(${CIFPP_LIB}
        PUBLIC Threads::Threads $<$<TARGET_EXISTS:std::atomic>:std::atomic>
        PRIVATE ZLIB::ZLIB)

    if(LibLZMA_FOUND)
        target_link_libraries(${CIFPP_LIB} PRIVATE LibLZMA::LibLZMA)
        set(LIBLZMA_DEPENDENCY "find_dependency(LibLZMA REQUIRED)")
    endif()

    if(PCRE2_FOUND)
        # target_link_libraries(${CIFPP_LIB} PRIVATE PkgConfig::PCRE2)
        # Don't use that line above, use the primitive ones below instead
        target_include_directories(${CIFPP_LIB} PRIVATE ${PCRE2_INCLUDE_DIRS})
        target_link_libraries(${CIFPP_LIB} PRIVATE ${PCRE2_LINK_LIBRARIES})
    else()
        target_link_libraries(${CIFPP_LIB} PRIVATE $<BUILD_INTERFACE:pcre2s>)
    endif()

    if(NOT STD_CHARCONV_COMPILING)
        get_target_property(FF_INC_DIR FastFloat::fast_float INTERFACE_INCLUDE_DIRECTORIES)
        target_include_directories(${CIFPP_LIB} PRIVATE ${FF_INC_DIR})
        target_compile_definitions(${CIFPP_LIB} PRIVATE USE_FAST_FLOAT)
    endif()

    if(CMAKE_CXX_COMPILER_ID STREQUAL "AppleClang")
        target_link_options(${CIFPP_LIB} PRIVATE -undefined dynamic_lookup)
    endif(CMAKE_CXX_COMPILER_ID STREQUAL "AppleClang")


    if(CIFPP_DATA_DIR)
        target_compile_definitions(${CIFPP_LIB} PUBLIC DATA_DIR="${CIFPP_DATA_DIR}")
        set_target_properties(${CIFPP_LIB} PROPERTIES CIFPP_DATA_DIR ${CIFPP_DATA_DIR})
    endif()

    if(CIFPP_CACHE_DIR)
        target_compile_definitions(${CIFPP_LIB} PUBLIC CACHE_DIR="${CIFPP_CACHE_DIR}")
    endif()


    # Install rules
    if(MODULE)

        install(TARGETS cifpp-module
            EXPORT cifpp-module-targets
            FILE_SET cifpp_module
            DESTINATION "${CIFPP_INSTALL_MODULEDIR}")

        install(EXPORT cifpp-module-targets
            NAMESPACE cifpp::
            DESTINATION "${CIFPP_INSTALL_CMAKEDIR}"
            FILE "cifpp-module-targets.cmake")
    else()
        install(TARGETS cifpp
            EXPORT cifpp-targets
            FILE_SET cifpp_classic
            DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})

        if(MSVC AND BUILD_SHARED_LIBS)
            install(
                FILES $<TARGET_PDB_FILE:cifpp>
                DESTINATION ${CMAKE_INSTALL_LIBDIR}
                OPTIONAL)
        endif()

        install(EXPORT cifpp-targets
            NAMESPACE cifpp::
            DESTINATION ${CIFPP_INSTALL_CMAKEDIR})
    endif()

    set_target_properties(${CIFPP_LIB} PROPERTIES
        VERSION ${PROJECT_VERSION}
        SOVERSION "${PROJECT_VERSION_MAJOR}.${PROJECT_VERSION_MINOR}"
        INTERFACE_cifpp_MAJOR_VERSION ${PROJECT_VERSION_MAJOR})

    set_property(
        TARGET ${CIFPP_LIB}
        APPEND
        PROPERTY COMPATIBLE_INTERFACE_STRING cifpp_MAJOR_VERSION)
endfunction()

create_library(cifpp-module TRUE)

install(
    FILES ${CMAKE_CURRENT_SOURCE_DIR}/rsrc/mmcif_ddl.dic
    ${CMAKE_CURRENT_SOURCE_DIR}/rsrc/mmcif_pdbx.dic
    ${CMAKE_CURRENT_SOURCE_DIR}/rsrc/mmcif_ma.dic
    DESTINATION ${CIFPP_DATA_INSTALL_DIR})

if(CIFPP_DATA_DIR AND CIFPP_DOWNLOAD_CCD)
    install(FILES ${COMPONENTS_CIF}
        DESTINATION ${CIFPP_DATA_INSTALL_DIR})
endif()

set(CONFIG_TEMPLATE_FILE ${CMAKE_CURRENT_SOURCE_DIR}/cmake/cifpp-config.cmake.in)

configure_package_config_file(
    ${CONFIG_TEMPLATE_FILE} ${CMAKE_CURRENT_BINARY_DIR}/cifpp/cifpp-config.cmake
    INSTALL_DESTINATION ${CIFPP_INSTALL_CMAKEDIR}
    PATH_VARS CIFPP_DATA_DIR)

write_basic_package_version_file(
    "${CMAKE_CURRENT_BINARY_DIR}/cifpp/cifpp-config-version.cmake"
    VERSION ${PROJECT_VERSION}
    COMPATIBILITY AnyNewerVersion)

install(
    FILES "${CMAKE_CURRENT_BINARY_DIR}/cifpp/cifpp-config.cmake"
    "${CMAKE_CURRENT_BINARY_DIR}/cifpp/cifpp-config-version.cmake"
    DESTINATION ${CIFPP_INSTALL_CMAKEDIR})

if(CIFPP_DOWNLOAD_CCD)
    # download the components.cif file from CCD
    set(COMPONENTS_CIF ${CMAKE_CURRENT_SOURCE_DIR}/rsrc/components.cif)

    if(EXISTS ${COMPONENTS_CIF})
        file(SIZE ${COMPONENTS_CIF} CCD_FILE_SIZE)

        if(CCD_FILE_SIZE EQUAL 0)
            message(STATUS "cifpp: Removing empty ${COMPONENTS_CIF} file")
            file(REMOVE "${COMPONENTS_CIF}")
        endif()
    endif()

    if(NOT EXISTS ${COMPONENTS_CIF})
        # Since the file(DOWNLOAD) command in cmake does not use compression, we try
        # to download the gzipped version and decompress it ourselves.
        find_program(GUNZIP gunzip)

        if(WIN32 OR GUNZIP STREQUAL "GUNZIP-NOTFOUND")
            file(
                DOWNLOAD https://files.wwpdb.org/pub/pdb/data/monomers/components.cif
                ${COMPONENTS_CIF}
                SHOW_PROGRESS
                STATUS CCD_FETCH_STATUS)
        else()
            if(NOT EXISTS "${COMPONENTS_CIF}.gz")
                file(
                    DOWNLOAD
                    https://files.wwpdb.org/pub/pdb/data/monomers/components.cif.gz
                    ${COMPONENTS_CIF}.gz
                    SHOW_PROGRESS
                    STATUS CCD_FETCH_STATUS)
            endif()

            add_custom_command(
                OUTPUT ${COMPONENTS_CIF}
                COMMAND "${GUNZIP}" ${COMPONENTS_CIF}.gz
                WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/rsrc/)

            add_custom_target(COMPONENTS ALL DEPENDS ${COMPONENTS_CIF})
        endif()

        # Do not continue if downloading went wrong
        list(POP_FRONT CCD_FETCH_STATUS CCD_FETCH_STATUS_CODE)

        if(CCD_FETCH_STATUS_CODE)
            message(
                FATAL_ERROR "cifpp: Error trying to download CCD file: ${CCD_FETCH_STATUS}")
        endif()
    endif()
endif()

if(BUILD_TESTING AND PROJECT_IS_TOP_LEVEL)
    add_subdirectory(test)
endif()

# Optionally install the update scripts for CCD and dictionary files
if(CIFPP_INSTALL_UPDATE_SCRIPT)
    configure_file(${CMAKE_CURRENT_SOURCE_DIR}/tools/update-libcifpp-data.in
        update-libcifpp-data @ONLY)

    if(${CMAKE_SYSTEM_NAME} STREQUAL "Linux" OR
        ${CMAKE_SYSTEM_NAME} STREQUAL "GNU" OR
        ${CMAKE_SYSTEM_NAME} STREQUAL "FreeBSD")
        install(
            FILES ${CMAKE_CURRENT_BINARY_DIR}/update-libcifpp-data
            DESTINATION ${CMAKE_INSTALL_SYSCONFDIR}/cron.weekly
            PERMISSIONS OWNER_EXECUTE OWNER_READ GROUP_EXECUTE GROUP_READ WORLD_EXECUTE
            WORLD_READ)
    else()
        message(FATAL_ERROR "cifpp: Don't know where to install the update script")
    endif()

    # a config file, to make it complete
    # install(DIRECTORY DESTINATION "${CMAKE_INSTALL_LOCALSTATEDIR}/libcifpp")
    if(NOT EXISTS "${CMAKE_INSTALL_SYSCONFDIR}/libcifpp.conf")
        file(
            WRITE ${CMAKE_CURRENT_BINARY_DIR}/libcifpp.conf
            [[# Uncomment the next line to enable automatic updates
# update=true
]])
        install(FILES ${CMAKE_CURRENT_BINARY_DIR}/libcifpp.conf
            DESTINATION ${CMAKE_INSTALL_SYSCONFDIR})
        install(
            CODE "message(\"cifpp: A configuration file has been written to ${CIFPP_ETC_DIR}/libcifpp.conf, please edit this file to enable automatic updates\")"
        )

        install(DIRECTORY DESTINATION ${CMAKE_INSTALL_SYSCONFDIR}/libcifpp/cache-update.d)
    endif()

    # target_compile_definitions(cifpp PUBLIC CACHE_DIR="${CIFPP_CACHE_DIR}")
endif()

# if(BUILD_DOCUMENTATION)
#     add_subdirectory(docs)
# endif()

# if(BUILD_EXAMPLES)
#     add_subdirectory(examples)
# endif()
