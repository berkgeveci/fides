#!/bin/sh
set -x

set -x

readonly viskores_repo="https://github.com/Viskores/viskores.git"
readonly viskores_commit="v1.0.0"

readonly viskores_root="$HOME/viskores"
readonly viskores_src="$viskores_root/src"
readonly viskores_build_root="$viskores_root/build"

git clone -b "$viskores_commit" "$viskores_repo" "$viskores_src"

cmake -GNinja \
    -S "$viskores_src" \
    -B "$viskores_build_root" \
    -DCMAKE_BUILD_TYPE=Release \
    -DBUILD_SHARED_LIBS=ON \
    -DBUILD_TESTING=OFF \
    -DCMAKE_INSTALL_PREFIX=/usr \
    -DCMAKE_INSTALL_LIBDIR=lib \
    -DViskores_ENABLE_TESTING=OFF \
    -DViskores_USE_DOUBLE_PRECISION=ON

cmake --build "$viskores_build_root"
cmake --build "$viskores_build_root" --target install

rm -rf "$viskores_root"
