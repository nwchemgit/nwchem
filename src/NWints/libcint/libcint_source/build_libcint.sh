#!/usr/bin/env bash
# Download libcint (https://github.com/sunqm/libcint, Apache-2.0), build a
# static library and install it in ./libcint_install, which
# config/makefile.h picks up (LIBCINT_HOME) when USE_LIBCINT=y.
#
#   LIBCINT_VERSION   release to fetch (default 6.2.1)
#   LIBCINT_SRC       use an existing source tree instead of downloading
#   CC                C compiler (should be the one used for NWChem)
#   CMAKE             cmake to use (otherwise the one in PATH)
set -e
mypwd=$(pwd)
if [[ -z "${CMAKE}" ]]; then
    CMAKE=cmake
fi
if [[ -z "$(command -v ${CMAKE})" ]]; then
    echo "ERROR: USE_LIBCINT=y needs cmake to build libcint, but cmake was not found." >&2
    echo "Install cmake (e.g. apt install cmake, brew install cmake, or" >&2
    echo "https://cmake.org/download/), or set CMAKE to its path, and rebuild." >&2
    exit 1
fi
LIBCINT_VERSION=${LIBCINT_VERSION:-6.2.1}
if [ -z "${LIBCINT_SRC}" ]; then
    TAR_NAME=libcint-${LIBCINT_VERSION}.tar.gz
    URL=https://github.com/sunqm/libcint/archive/refs/tags/v${LIBCINT_VERSION}.tar.gz
    if [ ! -f "${TAR_NAME}" ]; then
        if [ -n "$(command -v curl)" ]; then
            curl -L "${URL}" -o "${TAR_NAME}"
        elif [ -n "$(command -v wget)" ]; then
            wget -O "${TAR_NAME}" "${URL}"
        else
            echo curl and wget not installed; exit 1
        fi
    fi
    rm -rf libcint-src; mkdir libcint-src
    tar xzf "${TAR_NAME}" -C libcint-src --strip-components=1
    LIBCINT_SRC=$mypwd/libcint-src
fi
[ -z "${CC}" ] && CC=cc
rm -rf libcint_build libcint_install
mkdir libcint_build
cd libcint_build
${CMAKE} "${LIBCINT_SRC}" -DCMAKE_C_COMPILER=${CC} \
    -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX="$mypwd/libcint_install" \
    -DCMAKE_INSTALL_LIBDIR=lib -DBUILD_SHARED_LIBS=0 -DENABLE_STATIC=1 \
    -DWITH_FORTRAN=0 -DWITH_CINT2_INTERFACE=0 -DCMAKE_POSITION_INDEPENDENT_CODE=1
${CMAKE} --build . -j 4
${CMAKE} --install .
cd "$mypwd"
rm -rf libcint_build
ls libcint_install/lib libcint_install/include
