"""Checks of an installed -libs wheel: python check_libs.py PACKAGE LIBRARY,
e.g. fides_ir_libs fides_ir."""
import glob
import importlib
import os
import re
import shutil
import subprocess
import sys

package, library = sys.argv[1], sys.argv[2]
pkg = importlib.import_module(package)
configs = glob.glob(os.path.join(pkg.cmake_dir(), "*Config.cmake"))
if not configs:
    sys.exit(f"no CMake package in {pkg.cmake_dir()}")
libs = [f for f in os.listdir(pkg.lib_dir()) if f.startswith(f"lib{library}.")]
if not libs:
    sys.exit(f"no lib{library} in {pkg.lib_dir()}")
headers = glob.glob(os.path.join(pkg.include_dir(), "fides", "*.h"))
if not headers:
    sys.exit(f"no headers in {pkg.include_dir()}/fides")

# Everything the library exports is C++ in Fides' namespaces: no C symbols,
# so nothing third-party (RapidJSON is namespaced fidesrapidjson).
nm = shutil.which("nm")
if nm:
    path = os.path.join(pkg.lib_dir(), sorted(libs, key=len)[0])
    cmd = [nm, "-gU", path] if sys.platform == "darwin" else [nm, "-D", "--defined-only", path]
    names = [ln.split()[-1] for ln in subprocess.check_output(cmd, text=True).splitlines()
             if len(ln.split()) >= 3]
    # linker-defined markers (_init, __bss_start, __bss_end__ on aarch64, ...)
    marker = re.compile(r"^_*(init|fini|bss_start|bss_end|edata|end|etext|mh_execute_header)_*$")
    c_names = [n for n in names if not n.lstrip("_").startswith("Z") and not marker.match(n)]
    if c_names:
        sys.exit(f"{os.path.basename(path)} exports C symbols: {c_names[:10]}")
    print(f"lib{library}: {len(names)} exported symbols, all C++")
print(f"{package} ok: {len(headers)} headers, {configs[0]}")
