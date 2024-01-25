#!/bin/sh

cd /tmp
mkdir -p Software

#install cmake
cd /tmp/Software
curl -OL https://github.com/Kitware/CMake/releases/download/v3.26.3/cmake-3.26.3-Linux-x86_64.tar.gz
sha256sum="28d4d1d0db94b47d8dfd4f7dec969a3c747304f4a28ddd6fd340f553f2384dc2"
echo "$sha256sum  cmake-3.26.3-Linux-x86_64.tar.gz" > cmake.sha256sum
sha256sum --check cmake.sha256sum
tar xzf cmake-3.26.3-Linux-x86_64.tar.gz
mkdir -p /opt/cmake
mv cmake-3.26.3-Linux-x86_64/* /opt/cmake

cd /tmp
rm -rf Software/


