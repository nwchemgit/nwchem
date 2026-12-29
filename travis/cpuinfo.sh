#!/usr/bin/env bash
#git clone -q https://github.com/pytorch/cpuinfo
wget -q https://github.com/pytorch/cpuinfo/archive/refs/heads/main.tar.gz -O- |tar xzf -
cd cpuinfo-main
mkdir build && cd build
CC=gcc CMAKE_POLICY_VERSION_MINIMUM=3.5 cmake -DCPUINFO_BUILD_BENCHMARKS=OFF -DCPUINFO_BUILD_UNIT_TESTS=OFF   -DCPUINFO_BUILD_MOCK_TESTS=OFF  .. >& cmake.log
tail -20 cmake.log
make -j3 >& make.log
tail -3 make.log
./isa-info
./cpu-info
./cpu-info |grep -A 1 Microa|tail -1 |cut -d ' ' -f 2-3 |  sed -e "s/ //"
rm -f /tmp/microarch_$(id -u).txt
./cpu-info |grep -A 1 Microa|tail -1 |cut -d ' ' -f 2-3 |  sed -e "s/ //"> /tmp/microarch_$(id -u).txt
cd ../..
if [[ $(uname -s) == Linux ]]; then /usr/bin/lscpu ; fi
