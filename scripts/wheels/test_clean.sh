#!/bin/bash
# Test the wheels in a clean distro container, as a user would install them:
#
#   docker run --rm -v <wheelhouse>:/wh:ro -v <fides>:/src:ro ubuntu:24.04 bash -c \
#       "apt-get update && apt-get install -y python3-venv g++ cmake make && \
#        bash /src/scripts/wheels/test_clean.sh"
#
# /wh holds the conduit and fides wheels (numpy and adios2 come from PyPI).
# PY is the distro's python (default python3).
set -euo pipefail
PY=${PY:-python3}
cd /tmp
echo "== $(. /etc/os-release; echo $PRETTY_NAME), $($PY --version), glibc $(ldd --version | head -1 | awk '{print $NF}'), $(g++ --version | head -1)"
# the IR alone: no ADIOS2 comes with it
$PY -m venv ir && ir/bin/pip -q install --find-links /wh fides-ir
echo "fides-ir venv: $(ir/bin/pip list --format=freeze | tr '\n' ' ')"
mkdir -p run-ir && (cd run-ir && ../ir/bin/python -I /src/tests/python/test_fides_ir.py | tail -1)
$PY -m venv io && io/bin/pip -q install --find-links /wh fides-io
echo "fides-io venv: $(io/bin/pip list --format=freeze | tr '\n' ' ')"
mkdir -p run-io && (cd run-io && ../io/bin/python -I /src/tests/python/test_fides.py /src/tests | tail -1)
# C++ against the SDK wheels, given nothing but their CMake package directories
cmake -S /src/scripts/wheels/ir_consumer -B c-ir \
    -DFidesIR_DIR=$(ir/bin/python -m fides_ir_libs --cmake-dir) > c-ir.log 2>&1
cmake --build c-ir > c-ir-build.log 2>&1 && ./c-ir/produce
cmake -S /src/tests/install_test -B c-io \
    -DFides_DIR=$(io/bin/python -m fides_io_libs --cmake-dir) > c-io.log 2>&1
cmake --build c-io > c-io-build.log 2>&1 && ./c-io/install_test | tail -1
echo "== all passed"
