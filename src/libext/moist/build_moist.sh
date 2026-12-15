#!/usr/bin/env bash
#set -euo pipefail
if [[ "$BLAS_SIZE" == 4 ]] && [[ -z "$USE_64TO32"   ]] ; then
    if [[ "$NWCHEM_TARGET" != "LINUX" ]] && [[ "$NWCHEM_TARGET" != "MACX" ]] ; then
    echo USE_64TO32 must be set when BLAS_SIZE=4 on 64-bit architectures
    exit 1
    fi
fi
#force use of openblas for now
if [[ "$BLAS_SIZE" == 4 ]]  ; then
    mylapack=openblas
fi
if [[ "$BLAS_SIZE" == 8 ]]  ; then
    mylapack=openblas64
fi
if pkg-config --exists $mylapack; then
    echo "$mylapack found"
else
    echo "$mylapack required but not found (exit code $?)"
    exit 2
fi
VERSION=v2.0.0-alpha
rm -f moist.tar.gz
if [[  -z "${NWCHEM_TOP}" ]]; then
    dir3=$(dirname `pwd`)
    dir2=$(dirname "$dir3")
    NWCHEM_TOP=$(dirname "$dir2")
fi
echo nt is $NWCHEM_TOP
wget https://github.com/lukaswittmann/moist/archive/refs/tags/${VERSION}.tar.gz -O moist.tar.gz
#wget https://github.com/lukaswittmann/moist/archive/refs/tags/${VERSION}.tar.gz
tar xzf moist.tar.gz
rm moist.tar.gz
cd mois*
if [[ -z "$USE_OPENMP" ]]; then
    MESON_OPT=" -Dopenmp=false"
else
    MESON_OPT=" -Dopenmp=true"
fi
if [[ "$BLAS_SIZE" == 8 ]]  ; then
    MESON_OPT+=" -Dilp64=true"
fi
MESON_OPT+=" -Dlapack=openblas"
MESON_OPT+=" -Dlibdir=lib"
meson setup build --prefix=${NWCHEM_TOP}/src/libext/ -Dilp64=true $MESON_OPT 
meson configure build --prefix=${NWCHEM_TOP}/src/libext/ -Dilp64=true $MESON_OPT
meson install -C build
