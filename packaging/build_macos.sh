#!/bin/bash
# Build and test the macOS wheels on a Mac, the way cibuildwheel would,
# without installing python.org Pythons (uv provides the interpreters):
#
#   packaging/build_macos.sh OUTDIR [VERSION_SUFFIX]
#
# Builds fides-ir-libs, fides-ir (macOS 11.0+), fides-io-libs and fides-io
# (macOS 15.0+, as the adios2 wheels), each on the ones before it, repairs
# them with delocate as pyproject.toml's cibuildwheel settings do, audits the
# abi3 wheels, and tests them in fresh venvs (Python 3.12 and 3.13) and from
# C++. The Conduit wheels come from TestPyPI while they are only there
# (CONDUIT_INDEX). The wheels land in OUTDIR/wheelhouse; attach them to a
# GitHub release to publish them with the Linux wheels
# (.github/workflows/wheels.yml, input macos-release).
set -euo pipefail
OUT=$(mkdir -p "$1" && cd "$1" && pwd)
SUFFIX=${2:-}
SRC=$(cd "$(dirname "$0")/.." && pwd)
ARCH=$(uname -m)
CONDUIT_INDEX=${CONDUIT_INDEX:-https://test.pypi.org/simple/}

rm -rf "$OUT/src" "$OUT/raw" "$OUT/wheelhouse" "$OUT/test"
mkdir -p "$OUT/raw" "$OUT/wheelhouse" "$OUT/test"
rsync -a --exclude .git --exclude 'tests/data' "$SRC/" "$OUT/src/"
if [ -n "$SUFFIX" ]; then
  [[ "$SUFFIX" =~ ^(\.dev[0-9]+|(a|b|rc)[0-9]+(\.dev[0-9]+)?)$ ]] || \
    { echo "version suffix must be a pre-release such as .dev1, a1, rc1"; exit 1; }
  for p in "$OUT"/src/packaging/fides-*/pyproject.toml; do
    sed -i '' "s/^result = \"{value}\"$/result = \"{value}$SUFFIX\"/" "$p"
    grep -q "{value}$SUFFIX" "$p"
  done
fi

export UV_INDEX="$CONDUIT_INDEX" UV_INDEX_STRATEGY=unsafe-best-match UV_FIND_LINKS="$OUT/wheelhouse"
repair() { # wheel, then what to leave out (delocate --exclude substrings)
  local w=$1; shift
  local ex=(); for e in "$@"; do ex+=(--exclude "$e"); done
  uvx --from delocate delocate-wheel --require-archs "$ARCH" "${ex[@]}" \
      --ignore-missing-dependencies --no-sanitize-rpaths -w "$OUT/wheelhouse" -v "$w"
}
build() { # package, deployment target, then delocate excludes
  local p=$1 t=$2; shift 2
  MACOSX_DEPLOYMENT_TARGET=$t uv build --wheel --python 3.12 "$OUT/src/packaging/$p" -o "$OUT/raw"
  repair "$(ls -t "$OUT"/raw/${p//-/_}-[0-9]*.whl | head -1)" "$@"
}
# as [tool.cibuildwheel.macos] in the pyproject.toml files
build fides-ir-libs 11.0 libconduit
build fides-ir 11.0 libconduit libfides_ir
build fides-io-libs 15.0 libconduit libfides_ir libadios2
build fides-io 15.0 libconduit libfides libadios2
for w in "$OUT"/wheelhouse/fides_ir-[0-9]*.whl "$OUT"/wheelhouse/fides_io-[0-9]*.whl; do
  uvx abi3audit --strict "$w"
done

# as a user would: fresh venvs (no uv cache: a rebuilt wheel keeps its name)
cd "$OUT/test"
pre=$( [ -n "$SUFFIX" ] && echo --prerelease=allow || true )
for v in 3.12 3.13; do
  uv venv -q --python $v "venv$v"
  uv pip install -q --no-cache --python "venv$v/bin/python" $pre fides-io
  "venv$v/bin/python" -I "$SRC/packaging/tests/check_libs.py" fides_ir_libs fides_ir
  "venv$v/bin/python" -I "$SRC/packaging/tests/check_libs.py" fides_io_libs fides_core
  "venv$v/bin/python" -I "$SRC/tests/python/test_fides_ir.py"
  "venv$v/bin/python" -I "$SRC/packaging/tests/test_fides_io.py"
done
cmake -S "$SRC/packaging/tests/ir_consumer" -B ir_consumer \
      -DFidesIR_DIR="$(venv3.13/bin/python -m fides_ir_libs --cmake-dir)"
cmake --build ir_consumer && ./ir_consumer/produce
cmake -S "$SRC/tests/install_test" -B install_test \
      -DFides_DIR="$(venv3.13/bin/python -m fides_io_libs --cmake-dir)"
cmake --build install_test && ./install_test/install_test
ls -l "$OUT/wheelhouse"
