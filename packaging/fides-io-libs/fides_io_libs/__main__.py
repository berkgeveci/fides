import sys

from . import cmake_dir, include_dir, lib_dir, root_dir

_opts = {
    "--root": root_dir,
    "--lib-dir": lib_dir,
    "--include-dir": include_dir,
    "--cmake-dir": cmake_dir,
}

args = sys.argv[1:] or ["--root"]
for a in args:
    if a not in _opts:
        sys.exit("usage: python -m fides_io_libs [" + "|".join(_opts) + "]")
    print(_opts[a]())
