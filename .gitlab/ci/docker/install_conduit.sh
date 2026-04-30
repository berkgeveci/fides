#!/bin/sh

set -ex

if [ $# -ne 1 ]; then
    echo "Usage: $0 {mpi|nompi}"
    exit 1
fi

readonly build_type="$1"

readonly conduit_repo="https://github.com/llnl/conduit.git"
readonly conduit_commit="v0.9.6"

readonly conduit_root="$HOME/conduit"
readonly conduit_src="$conduit_root/src"
readonly conduit_build_root="$conduit_root/build"

git clone -b "$conduit_commit" --recursive "$conduit_repo" "$conduit_src"

conduit_build () {
    local subdir="$1"
    shift

    cmake -GNinja \
        -S "${conduit_src}/src" \
        -B "${conduit_build_root}/${subdir}" \
        -DCMAKE_BUILD_TYPE=Release \
        -DBUILD_SHARED_LIBS=ON \
        -DENABLE_PYTHON=ON \
        -DCMAKE_INSTALL_PREFIX=/usr \
        -DCMAKE_INSTALL_LIBDIR=lib \
        "$@"
    cmake --build "$conduit_build_root/$subdir"
    cmake --build "$conduit_build_root/$subdir" --target install
}

case $build_type in
  mpi)
    echo "Enabling MPI in Conduit build"
    conduit_build openmpi \
        -DENABLE_MPI=ON
    ;;
  nompi)
    echo "Disabling MPI in Conduit build"
    conduit_build nompi \
        -DENABLE_MPI=OFF
    ;;
  *)
    echo "Unrecognized argument: ${build_type}"
    exit 1
    ;;
esac

rm -rf "$conduit_root"
