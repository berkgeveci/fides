#!/bin/sh

set -ex

if [ $# -ne 1 ]; then
    echo "Usage: $0 {mpi|nompi}"
    exit 1
fi

readonly build_type="$1"

readonly vtk_repo="https://gitlab.kitware.com/vtk/vtk.git"
readonly vtk_commit="v9.6.0"

readonly vtk_root="$HOME/vtk"
readonly vtk_src="$vtk_root/src"
readonly vtk_build_root="$vtk_root/build"

git clone -b "$vtk_commit" --recursive "$vtk_repo" "$vtk_src"

vtk_build () {
    local subdir="$1"
    shift

    cmake -GNinja \
        -S "$vtk_src" \
        -B "$vtk_build_root/$subdir" \
        -DCMAKE_BUILD_TYPE=Release \
        -DBUILD_SHARED_LIBS=ON \
        -DVTK_BUILD_TESTING=OFF \
        -DVTK_BUILD_EXAMPLES=OFF \
        -DCMAKE_INSTALL_PREFIX=/usr \
        -DCMAKE_INSTALL_LIBDIR=lib \
        -DVTK_DEBUG_LEAKS:BOOL=ON \
        -DVTK_WRAP_PYTHON=ON \
        -DVTK_GROUP_ENABLE_Rendering=NO \
        -DVTK_MODULE_ENABLE_VTK_IOFides=NO \
        "$@"
    cmake --build "$vtk_build_root/$subdir"
    cmake --build "$vtk_build_root/$subdir" --target install
}

case $build_type in
  mpi)
    echo "Enabling MPI in VTK build"
    vtk_build openmpi \
        -DVTK_USE_MPI=ON
    ;;
  nompi)
    echo "Disabling MPI in VTK build"
    vtk_build nompi \
        -DVTK_USE_MPI=OFF
    ;;
  *)
    echo "Unrecognized argument: ${build_type}"
    exit 1
    ;;
esac

rm -rf "$vtk_root"
