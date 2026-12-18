#!/bin/bash
# Build the Linux fides-ir and fides-io wheels inside quay.io/pypa/manylinux_2_28_x86_64:
#
#   docker run --rm -u $(id -u):$(id -g) -v <work>:/work -v <fides>:/src \
#       -e PYVER=cp313-cp313 quay.io/pypa/manylinux_2_28_x86_64 \
#       bash /src/scripts/wheels/manylinux_build.sh
#
# /work/wheelhouse must hold the Linux conduit-libs and conduit wheels; adios2
# comes from PyPI. The wheels land in /work/build/fides-$PYVER/dist.
set -euo pipefail
export HOME=/work/home; mkdir -p $HOME
JOBS=${JOBS:-16}
PYVER=${PYVER:-cp313-cp313}
ADIOS2=${ADIOS2:-2.13.0.3000}
V=/work/venv-fides-$PYVER
[ -x $V/bin/python ] || uv venv -q --python /opt/python/$PYVER/bin/python $V
uv pip install -q --python $V/bin/python --find-links /work/wheelhouse \
    conduit-libs conduit adios2==$ADIOS2 numpy pybind11 ninja
export PATH=$V/bin:$PATH
python /src/scripts/wheels/build_wheels.py --build-dir /work/build/fides-$PYVER \
    --python $V/bin/python --stages ir,io --jobs $JOBS
