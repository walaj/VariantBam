cmake_minimum_required(VERSION 3.14)
project(VariantBam VERSION 1.5.0 LANGUAGES CXX)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# ---------------------------------------------------------------------------
# SeqLib (git submodule). VariantBam only needs the BAM I/O and read-filter
# parts of SeqLib, so those sources are compiled directly here. This avoids
# building the BWA and fermi-lite submodules of SeqLib (which VariantBam does
# not use, and which need x86 SSE intrinsics), so VariantBam builds on any
# architecture that htslib supports (x86_64, arm64, ...).
# ---------------------------------------------------------------------------
set(SEQLIB_DIR "${CMAKE_CURRENT_SOURCE_DIR}/SeqLib")
if(NOT EXISTS "${SEQLIB_DIR}/SeqLib/BamReader.h")
  message(FATAL_ERROR
    "SeqLib submodule not found. Run:\n  git submodule update --init SeqLib")
endif()

# ---------------------------------------------------------------------------
# htslib: -DHTSLIB_DIR=/prefix, then pkg-config, then default search paths
# ---------------------------------------------------------------------------
set(HTSLIB_DIR "" CACHE PATH "Prefix of an htslib install or build tree (optional)")

add_library(vb_htslib INTERFACE)
set(VB_HTSLIB_FOUND FALSE)

if(HTSLIB_DIR)
  find_path(VB_HTS_INCLUDE NAMES htslib/sam.h
            HINTS "${HTSLIB_DIR}" "${HTSLIB_DIR}/include" NO_DEFAULT_PATH)
  find_library(VB_HTS_LIBRARY NAMES hts
               HINTS "${HTSLIB_DIR}" "${HTSLIB_DIR}/lib" "${HTSLIB_DIR}/lib64" NO_DEFAULT_PATH)
  if(NOT VB_HTS_INCLUDE OR NOT VB_HTS_LIBRARY)
    message(FATAL_ERROR "htslib not found under HTSLIB_DIR=${HTSLIB_DIR}")
  endif()
  target_include_directories(vb_htslib INTERFACE "${VB_HTS_INCLUDE}")
  target_link_libraries(vb_htslib INTERFACE "${VB_HTS_LIBRARY}")
  set(VB_HTSLIB_FOUND TRUE)
  message(STATUS "htslib: ${VB_HTS_LIBRARY} (from HTSLIB_DIR)")
endif()

if(NOT VB_HTSLIB_FOUND)
  find_package(PkgConfig QUIET)
  if(PkgConfig_FOUND)
    pkg_check_modules(HTSLIB_PC QUIET IMPORTED_TARGET htslib)
    if(HTSLIB_PC_FOUND)
      target_link_libraries(vb_htslib INTERFACE PkgConfig::HTSLIB_PC)
      set(VB_HTSLIB_FOUND TRUE)
      message(STATUS "htslib: ${HTSLIB_PC_VERSION} (via pkg-config)")
    endif()
  endif()
endif()

if(NOT VB_HTSLIB_FOUND)
  find_path(VB_HTS_INCLUDE NAMES htslib/sam.h)
  find_library(VB_HTS_LIBRARY NAMES hts)
  if(VB_HTS_INCLUDE AND VB_HTS_LIBRARY)
    target_include_directories(vb_htslib INTERFACE "${VB_HTS_INCLUDE}")
    target_link_libraries(vb_htslib INTERFACE "${VB_HTS_LIBRARY}")
    set(VB_HTSLIB_FOUND TRUE)
    message(STATUS "htslib: ${VB_HTS_LIBRARY}")
  endif()
endif()

if(NOT VB_HTSLIB_FOUND)
  message(FATAL_ERROR
    "htslib not found. Install it (e.g. `apt install libhts-dev`, "
    "`brew install htslib`, `conda install -c bioconda htslib`) or pass "
    "-DHTSLIB_DIR=/path/to/htslib")
endif()

find_package(Threads REQUIRED)
find_package(ZLIB REQUIRED)

# ---------------------------------------------------------------------------
# The subset of SeqLib that VariantBam uses
# ---------------------------------------------------------------------------
add_library(vb_seqlib STATIC
  ${SEQLIB_DIR}/src/BamHeader.cpp
  ${SEQLIB_DIR}/src/BamReader.cpp
  ${SEQLIB_DIR}/src/BamRecord.cpp
  ${SEQLIB_DIR}/src/BamWriter.cpp
  ${SEQLIB_DIR}/src/GenomicRegion.cpp
  ${SEQLIB_DIR}/src/ReadFilter.cpp
  ${SEQLIB_DIR}/src/jsoncpp.cpp)
target_include_directories(vb_seqlib PUBLIC "${SEQLIB_DIR}")
# HAVE_C11 turns on the Aho-Corasick motif matching in SeqLib
target_compile_definitions(vb_seqlib PUBLIC HAVE_C11=1)
target_link_libraries(vb_seqlib PUBLIC vb_htslib ZLIB::ZLIB Threads::Threads)
set_source_files_properties(${SEQLIB_DIR}/src/jsoncpp.cpp
  PROPERTIES COMPILE_FLAGS "-Wno-deprecated-declarations")

# ---------------------------------------------------------------------------
# variant
# ---------------------------------------------------------------------------
add_executable(variant
  src/variant.cpp
  src/VariantBamWalker.cpp
  src/BamStats.cpp
  src/STCoverage.cpp
  src/Histogram.cpp)
target_compile_definitions(variant PRIVATE VARIANTBAM_VERSION="${PROJECT_VERSION}")
target_compile_options(variant PRIVATE -Wall -Wextra)
target_link_libraries(variant PRIVATE vb_seqlib)

include(GNUInstallDirs)
install(TARGETS variant RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})

# ---------------------------------------------------------------------------
# tests (need samtools and python3 on the PATH; skipped otherwise)
# ---------------------------------------------------------------------------
include(CTest)
if(BUILD_TESTING)
  find_program(SAMTOOLS_EXE samtools)
  find_program(PYTHON3_EXE python3)
  if(SAMTOOLS_EXE AND PYTHON3_EXE)
    add_test(NAME variantbam_regression
             COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/test/run_tests.sh
                     $<TARGET_FILE:variant> ${CMAKE_CURRENT_BINARY_DIR}/test_work)
  else()
    message(STATUS "samtools and/or python3 not found: regression tests disabled")
  endif()
endif()
