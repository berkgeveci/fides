#!/bin/sh

cd /tmp
mkdir -p Software

# Install ADIOS2
cd /tmp/Software
git clone https://github.com/ornladios/ADIOS2.git --single-branch --branch master
cd ADIOS2
git checkout $ADIOS_HASH_ENV
cd ..
mkdir -p ADIOS2-build
cd ADIOS2-build
cmake -GNinja \
    -DCMAKE_INSTALL_PREFIX=/opt/adios2 \
    -DADIOS2_BUILD_TESTING=OFF \
    -DADIOS2_BUILD_EXAMPLES=OFF \
    -DADIOS2_USE_Endian_Reverse=ON \
    ../ADIOS2
ninja
ninja install

cd /tmp
rm -fr Software/
