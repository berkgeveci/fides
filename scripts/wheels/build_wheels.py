#!/usr/bin/env python3
###############################################################################
# Build the Fides wheels (prototype, macOS and Linux).
#
#   wheel          site-packages              what
#   fides-ir-libs  fides_ir_libs/             libfides_ir, headers, CMake package FidesIR
#   fides-ir       fides_ir/                  Python package fides_ir (IR, Data)
#   fides-io-libs  fides_io_libs/             libfides_core, headers, CMake package Fides
#   fides-io       fides/                     Python package fides (Reader, Writer)
#   fides-io-mpi   fides_io_libs/mpi/<abi>/   one MPI build of libfides_core per MPI ABI,
#                  fides/_<abi>/              and of the Python module
#
# The -libs wheels are install prefixes inside a package (as conduit-libs is):
# C++ projects build against them with
#   cmake -DFidesIR_DIR=$(python -m fides_ir_libs --cmake-dir)
#   cmake -DFides_DIR=$(python -m fides_io_libs --cmake-dir)
# and the CMake packages find their sibling dependency wheels themselves.
#
# Stages, each building on the wheels of the one before, installed into the
# build python as a user would install them:
#   ir   fides-ir-libs + fides-ir      on conduit-libs, conduit
#   io   fides-io-libs + fides-io      on fides-ir-libs, conduit-libs, adios2
#   mpi  fides-io-mpi                  on the above and adios2-mpi, per ABI
#
# Example:
#   uv pip install --python $PY conduit_libs-*.whl conduit-*.whl adios2-*.whl pybind11 numpy
#   python scripts/wheels/build_wheels.py --build-dir /path/to/build --python $PY
###############################################################################

import argparse
import base64
import hashlib
import os
import platform
import shutil
import subprocess
import sys
import zipfile
from pathlib import Path

IS_MAC = sys.platform == "darwin"
SYSTEM_LIB_PREFIXES = ("/usr/lib/", "/System/Library/")
# Linux: libraries every manylinux platform provides (and the loader)
ELF_SYSTEM_LIBS = ("libc.so", "libm.so", "libdl.so", "librt.so", "libpthread.so",
                   "libgcc_s.so", "libstdc++.so", "ld-linux", "libutil.so")
RELATIVE_PREFIXES = ("@rpath/", "@loader_path/", "@executable_path/")
# MPI is referenced by its install name only: mpi4py (or the program) loads it.
MPI_LIB_PREFIXES = ("libmpi", "libpmpi", "libopen-pal", "libopen-rte", "libpmix")

SUMMARY = {
    "fides-ir-libs": "Fides intermediate representation: C++ library, headers and CMake package",
    "fides-ir": "Fides intermediate representation: Python package (fides_ir)",
    "fides-io-libs": "Fides: C++ library, headers and CMake package of the ADIOS2 reader/writer",
    "fides-io": "Fides: read and write ADIOS2 data through a Conduit-based IR (Python)",
    "fides-io-mpi": "Fides: MPI builds of fides-io, one per MPI ABI",
}


def log(msg):
    print(f"[build_wheels] {msg}", flush=True)


def run(cmd, **kwargs):
    cmd = [str(c) for c in cmd]
    print("+ " + " ".join(cmd), flush=True)
    subprocess.check_call(cmd, **kwargs)


def output(cmd):
    return subprocess.check_output([str(c) for c in cmd], text=True)


def py_output(python, code):
    return output([python, "-c", code]).strip()


def site_packages(python):
    return Path(py_output(python, "import sysconfig;print(sysconfig.get_paths()['purelib'])"))


def pip_install(python, wheels):
    """Install wheels into the venv of python (uv venvs have no pip)."""
    uv = shutil.which("uv")
    if uv:
        run([uv, "pip", "install", "--python", python, "--no-deps", "--reinstall", "--no-cache"]
            + list(wheels))
    else:
        run([python, "-m", "pip", "install", "--no-deps", "--force-reinstall"] + list(wheels))


###############################################################################
# Mach-O
###############################################################################
def is_macho(path):
    if path.is_symlink() or not path.is_file():
        return False
    with open(path, "rb") as f:
        magic = f.read(4)
    return magic in (b"\xcf\xfa\xed\xfe", b"\xca\xfe\xba\xbe", b"\xfe\xed\xfa\xcf")


def macho_deps(path):
    lines = output(["otool", "-L", path]).splitlines()[1:]
    deps = [ln.strip().split(" (compatibility")[0].strip() for ln in lines if ln.strip()]
    if path.suffix == ".dylib" and deps:
        deps = deps[1:]  # its own id
    return deps


def macho_id(path):
    out = output(["otool", "-D", path]).splitlines()
    return out[1].strip() if len(out) > 1 else None


def macho_rpaths(path):
    out = output(["otool", "-l", path]).splitlines()
    rpaths = []
    for i, line in enumerate(out):
        if line.strip() == "cmd LC_RPATH":
            for j in range(i, min(i + 4, len(out))):
                s = out[j].strip()
                if s.startswith("path "):
                    rpaths.append(s[len("path "):].split(" (offset")[0])
                    break
    return rpaths


def library_index(site, roots):
    """{library name: its directory relative to site} for the dylibs below roots."""
    index = {}
    for rel in roots:
        root = site / rel
        if not root.is_dir():
            continue
        for p in root.rglob("*.dylib" if IS_MAC else "*.so*"):
            rel = p.parent.relative_to(site).as_posix()
            if index.setdefault(p.name, rel) != rel:
                raise RuntimeError(f"{p.name} is in both {index[p.name]} and {rel}")
    return index


def is_elf(path):
    if path.is_symlink() or not path.is_file():
        return False
    with open(path, "rb") as f:
        return f.read(4) == b"\x7fELF"


def elf_needed(path):
    return output(["patchelf", "--print-needed", path]).split()


def elf_rpaths(path):
    return [r for r in output(["patchelf", "--print-rpath", path]).strip().split(":") if r]


def relink_elf(staging, roots, dep_site, dep_packages):
    """relink() for Linux: one $ORIGIN-relative RPATH per directory that holds
    a DT_NEEDED library, in staging or in the dependency packages."""
    own = library_index(staging, roots)
    deps = library_index(dep_site, dep_packages)
    problems = []
    binaries = [p for rel in roots for p in (staging / rel).rglob("*") if is_elf(p)]
    for f in binaries:
        rel_parent = f.parent.relative_to(staging).as_posix()
        dirs = []
        for name in elf_needed(f):
            if name.startswith(ELF_SYSTEM_LIBS) or name.startswith(MPI_LIB_PREFIXES):
                continue
            where = own.get(name, deps.get(name))
            if where is None:
                problems.append(f"{f.relative_to(staging)}: {name} is in no package")
            elif where not in dirs:
                dirs.append(where)
        rpath = ":".join("$ORIGIN" if os.path.relpath(d, rel_parent) == "."
                         else f"$ORIGIN/{os.path.relpath(d, rel_parent)}" for d in dirs)
        run(["patchelf", "--remove-rpath", f])
        if rpath:
            run(["patchelf", "--set-rpath", rpath, f])
        # as the loader would
        subs = [r.replace("$ORIGIN", "", 1).lstrip("/") for r in elf_rpaths(f)]
        for name in elf_needed(f):
            if name.startswith(ELF_SYSTEM_LIBS) or name.startswith(MPI_LIB_PREFIXES):
                continue
            if not any(Path(os.path.normpath(site / rel_parent / sub / name)).exists()
                       for site in (staging, dep_site) for sub in subs):
                problems.append(f"{f.relative_to(staging)}: {name} does not resolve via {subs}")
    if problems:
        raise RuntimeError("ELF check failed:\n  " + "\n  ".join(problems))
    log(f"RPATHs ok for {len(binaries)} binaries in {', '.join(roots)}")
    # what auditwheel must leave out: everything from other wheels, which for
    # one wheel of a stage includes the libraries of the stage's other wheel
    return sorted({n for f in binaries for n in elf_needed(f)
                   if n in deps or n in own or n.startswith(MPI_LIB_PREFIXES)})


def auditwheel_check(whl, plat, external):
    """
    auditwheel must find the wheel consistent with its manylinux tag, with the
    libraries of the dependency wheels (external) left out, and graft nothing.
    """
    out_dir = whl.parent / "auditwheel"
    if out_dir.exists():
        shutil.rmtree(out_dir)
    cmd = ["auditwheel", "repair", "--plat", plat, "-w", out_dir, whl]
    for name in external:
        cmd += ["--exclude", name]
    run(cmd)
    repaired = next(out_dir.glob("*.whl"))
    grafted = [n for n in zipfile.ZipFile(repaired).namelist() if ".libs/" in n]
    shutil.rmtree(out_dir)
    if grafted:
        raise RuntimeError(f"{whl.name}: auditwheel had to graft {grafted}")
    log(f"auditwheel: {whl.name} is {plat}, nothing grafted")


def relink(staging, roots, dep_site, dep_packages):
    """
    Give every binary below roots (directories of staging, which is laid out
    as site-packages) the install names and RPATHs it needs once installed:
    its id @rpath/<name>, each dependency @rpath/<name>, and an
    @loader_path-relative RPATH to each directory holding one, below roots
    or in the dependency packages installed in dep_site. Then check, as the
    loader would, that every @rpath dependency resolves.
    """
    if not IS_MAC:
        return relink_elf(staging, roots, dep_site, dep_packages)
    own = library_index(staging, roots)
    deps = library_index(dep_site, dep_packages)
    problems = []
    binaries = [p for rel in roots for p in (staging / rel).rglob("*") if is_macho(p)]
    for f in binaries:
        rel_parent = f.parent.relative_to(staging).as_posix()
        if f.suffix == ".dylib" and macho_id(f) != f"@rpath/{f.name}":
            run(["install_name_tool", "-id", f"@rpath/{f.name}", f])
        dirs = []
        for dep in macho_deps(f):
            if dep.startswith(SYSTEM_LIB_PREFIXES):
                continue
            base = os.path.basename(dep)
            if base.startswith(MPI_LIB_PREFIXES):
                if not dep.startswith("@rpath/"):
                    run(["install_name_tool", "-change", dep, f"@rpath/{base}", f])
                continue
            where = own.get(base, deps.get(base))
            if where is None:
                problems.append(f"{f.relative_to(staging)}: {dep} is in no package")
                continue
            if dep != f"@rpath/{base}":
                run(["install_name_tool", "-change", dep, f"@rpath/{base}", f])
            if where not in dirs:
                dirs.append(where)
        for rp in macho_rpaths(f):
            run(["install_name_tool", "-delete_rpath", rp, f])
        for d in dirs:
            rp = os.path.relpath(d, rel_parent)
            run(["install_name_tool", "-add_rpath",
                 "@loader_path" if rp == "." else f"@loader_path/{rp}", f])
        run(["codesign", "--force", "--sign", "-", f],
            stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)

        # as the loader would: each @rpath dependency through one RPATH
        rpaths = macho_rpaths(f)
        for dep in macho_deps(f):
            name = dep[len("@rpath/"):] if dep.startswith("@rpath/") else None
            if name is None or name.startswith(MPI_LIB_PREFIXES):
                continue
            found = False
            for rp in rpaths:
                sub = rp[len("@loader_path"):].lstrip("/")
                for site in (staging, dep_site):
                    if Path(os.path.normpath(site / rel_parent / sub / name)).exists():
                        found = True
            if not found:
                problems.append(f"{f.relative_to(staging)}: {dep} does not resolve via {rpaths}")
    if problems:
        raise RuntimeError("Mach-O check failed:\n  " + "\n  ".join(problems))
    log(f"install names and RPATHs ok for {len(binaries)} binaries in {', '.join(roots)}")
    return []


###############################################################################
# Wheels
###############################################################################
def urlsafe_b64(digest):
    return base64.urlsafe_b64encode(digest).rstrip(b"=").decode("ascii")


def write_wheel(out_dir, name, version, tag, staging, packages, requires, license_file):
    """Pack the given top-level directories of staging into a wheel."""
    dist = name.replace("-", "_")
    dist_info = f"{dist}-{version}.dist-info"
    whl = out_dir / f"{dist}-{version}-{tag}.whl"
    out_dir.mkdir(parents=True, exist_ok=True)
    if whl.exists():
        whl.unlink()
    metadata = [
        "Metadata-Version: 2.1",
        f"Name: {name}",
        f"Version: {version}",
        f"Summary: {SUMMARY[name]}",
        "Home-page: https://gitlab.kitware.com/vtk/fides",
        "License: BSD-3-Clause",
        "Requires-Python: >=3.9",
    ] + [f"Requires-Dist: {r}" for r in requires]
    # A line break inside a header ends the header block.
    for line in metadata:
        if "\n" in line or "\r" in line:
            sys.exit(f"wheel metadata line contains a line break: {line!r}")
    wheel_meta = ["Wheel-Version: 1.0", "Generator: fides build_wheels.py",
                  "Root-Is-Purelib: false", f"Tag: {tag}"]
    records = []

    def add(zf, arcname, data, mode=0o644):
        info = zipfile.ZipInfo(arcname, date_time=(2016, 1, 1, 0, 0, 0))
        info.compress_type = zipfile.ZIP_DEFLATED
        info.external_attr = mode << 16
        zf.writestr(info, data)
        records.append(f"{arcname},sha256={urlsafe_b64(hashlib.sha256(data).digest())},{len(data)}")

    with zipfile.ZipFile(whl, "w", zipfile.ZIP_DEFLATED) as zf:
        for pkg in packages:
            for p in sorted((staging / pkg).rglob("*")):
                if p.is_dir() or "__pycache__" in p.parts:
                    continue
                src = p.resolve() if p.is_symlink() else p
                add(zf, p.relative_to(staging).as_posix(), src.read_bytes(),
                    0o755 if os.access(src, os.X_OK) else 0o644)
        add(zf, f"{dist_info}/METADATA", ("\n".join(metadata) + "\n").encode())
        add(zf, f"{dist_info}/WHEEL", ("\n".join(wheel_meta) + "\n").encode())
        if license_file.exists():
            add(zf, f"{dist_info}/LICENSE", license_file.read_bytes())
        records.append(f"{dist_info}/RECORD,,")
        zf.writestr(f"{dist_info}/RECORD", "\n".join(records) + "\n")
    log(f"wrote {whl.name} ({whl.stat().st_size / 1e6:.1f} MB)")
    return whl


def python_tag(python):
    major, minor, abiflags = py_output(
        python, "import sys,sysconfig;print(sys.version_info[0],sys.version_info[1],"
                "sysconfig.get_config_var('abiflags') or '-')").split()
    abiflags = "" if abiflags == "-" else abiflags
    return f"cp{major}{minor}-cp{major}{minor}{abiflags}"


def platform_tag(deployment_target):
    if not IS_MAC:
        # built in a manylinux_2_28 container; auditwheel_check verifies it
        return f"manylinux_2_28_{platform.machine()}"
    major, minor = deployment_target.split(".")[:2]
    if major != "10":
        minor = "0"
    return f"macosx_{major}_{minor}_{platform.machine()}"


LIBS_INIT = '''"""{title}

This package is a relocatable install prefix (lib/, include/, lib/cmake/).
C++ projects build against it:

    cmake -D{var}=$(python -m {pkg} --cmake-dir) ...
"""
import os

__version__ = "{version}"

_root = os.path.dirname(os.path.abspath(__file__))


def root_dir():
    """the install prefix"""
    return _root


def lib_dir(mpi_abi=None):
    """the libraries; with mpi_abi, that MPI build's (fides-io-mpi)"""
    return os.path.join(_root, *(["mpi", mpi_abi] if mpi_abi else []), "lib")


def include_dir(mpi_abi=None):
    return os.path.join(_root, *(["mpi", mpi_abi] if mpi_abi else []), "include")


def cmake_dir(mpi_abi=None):
    """the directory holding {config} (use as {var})"""
    return os.path.join(lib_dir(mpi_abi), "cmake", "{cmake}")
'''

LIBS_MAIN = '''import sys

from . import cmake_dir, include_dir, lib_dir, root_dir

_opts = {{
    "--root": root_dir,
    "--lib-dir": lib_dir,
    "--include-dir": include_dir,
    "--cmake-dir": cmake_dir,
}}

usage = "usage: python -m {pkg} [" + "|".join(_opts) + "] [--mpi ABI]"
args = sys.argv[1:] or ["--root"]
abi = None
if "--mpi" in args:
    i = args.index("--mpi")
    if i + 1 >= len(args):
        sys.exit(usage)
    abi = args[i + 1]
    del args[i:i + 2]
for a in args:
    if a not in _opts:
        sys.exit(usage)
    print(_opts[a]() if a == "--root" else _opts[a](abi))
'''


def write_libs_package(pkg_dir, title, var, config, cmake, version):
    pkg = pkg_dir.name
    fields = dict(title=title, var=var, pkg=pkg, config=config, cmake=cmake, version=version)
    (pkg_dir / "__init__.py").write_text(LIBS_INIT.format(**fields))
    (pkg_dir / "__main__.py").write_text(LIBS_MAIN.format(**fields))


###############################################################################
# Stages
###############################################################################
class Build:
    def __init__(self, args):
        self.args = args
        self.repo = Path(__file__).resolve().parents[2]
        self.version = (self.repo / "version.txt").read_text().strip()
        self.root = Path(args.build_dir).resolve()
        self.dist = self.root / "dist"
        self.python = args.python
        self.site = site_packages(self.python)
        self.plat = platform_tag(args.deployment_target)
        self.license = self.repo / "LICENSE.txt"

    def check(self, wheels, external):
        if not IS_MAC:
            for w in wheels:
                auditwheel_check(w, self.plat, external)

    def require(self, site, *rels):
        for rel in rels:
            if not (site / rel).exists():
                sys.exit(f"missing in {site}: {rel} (install the dependency wheels first)")

    def common_cmake(self, python, site):
        pybind11_dir = py_output(python, "import pybind11;print(pybind11.get_cmake_dir())")
        return [
            "-G", "Ninja",
            "-DCMAKE_BUILD_TYPE=Release",
            "-DBUILD_SHARED_LIBS=ON",
            "-DCMAKE_INSTALL_RPATH=",
            "-DCMAKE_INSTALL_RPATH_USE_LINK_PATH=OFF",
            "-DCMAKE_MACOSX_RPATH=ON",
            f"-DCMAKE_OSX_DEPLOYMENT_TARGET={self.args.deployment_target}" if IS_MAC else "",
            f"-DPython3_EXECUTABLE={python}",
            f"-Dpybind11_DIR={pybind11_dir}",
            f"-DConduit_DIR={site / 'conduit_libs/lib/cmake/conduit'}",
            # the wheels' version (version.txt), whatever tags the checkout has
            f"-DFIDES_GIT_DESCRIBE=v{self.version}",
        ]

    def cmake(self, src, build, cmake_args):
        if build.exists() and self.args.fresh:
            shutil.rmtree(build)
        run(["cmake", "-S", src, "-B", build]
            + [a for a in cmake_args if a] + self.args.cmake_args)
        run(["cmake", "--build", build, "-j", str(self.args.jobs)])

    def install(self, build, staging):
        if staging.exists():
            shutil.rmtree(staging)
        staging.mkdir(parents=True)
        run(["cmake", "--install", build])

    def deps(self, python, *names):
        """The versions of the dependency wheels installed for python, to pin."""
        return {n: py_output(python, f"import importlib.metadata as m;print(m.version('{n}'))")
                for n in names}

    def stage_ir(self):
        self.require(self.site, "conduit_libs/lib/cmake/conduit", "conduit")
        dep = self.deps(self.python, "conduit-libs", "conduit")
        staging = self.root / "staging-ir"
        build = self.root / "build-ir"
        self.cmake(self.repo / "ir", build, self.common_cmake(self.python, self.site) + [
            f"-DCMAKE_INSTALL_PREFIX={staging / 'fides_ir_libs'}",
            "-DFIDES_INSTALL_LIB_DIR=lib",
            "-DFIDES_INSTALL_INCLUDE_DIR=include/fides",
            "-DFIDES_IR_INSTALL_CMAKE_DIR=lib/cmake/fides_ir",
            "-DFIDES_IR_ENABLE_PYTHON=ON",
            f"-DFIDES_PYTHON_MODULE_DIR={staging}",
        ])
        self.install(build, staging)
        write_libs_package(staging / "fides_ir_libs",
                           "Fides intermediate representation: libfides_ir, headers and CMake package.",
                           "FidesIR_DIR", "FidesIRConfig.cmake", "fides_ir", self.version)
        external = relink(staging, ["fides_ir_libs", "fides_ir"], self.site, ["conduit_libs"])
        v = self.version
        wheels = [
            write_wheel(self.dist, "fides-ir-libs", v, f"py3-none-{self.plat}", staging,
                        ["fides_ir_libs"], [f"conduit-libs=={dep['conduit-libs']}"], self.license),
            write_wheel(self.dist, "fides-ir", v, f"{python_tag(self.python)}-{self.plat}", staging,
                        ["fides_ir"],
                        [f"fides-ir-libs=={v}", f"conduit=={dep['conduit']}", "numpy"],
                        self.license),
        ]
        self.check(wheels, external)
        pip_install(self.python, wheels)
        return wheels

    def stage_io(self):
        self.require(self.site, "fides_ir_libs/lib/cmake/fides_ir", "adios2/cmake/adios2")
        dep = self.deps(self.python, "conduit-libs", "conduit", "adios2")
        staging = self.root / "staging-io"
        build = self.root / "build-io"
        self.cmake(self.repo, build, self.common_cmake(self.python, self.site) + [
            f"-DCMAKE_INSTALL_PREFIX={staging / 'fides_io_libs'}",
            "-DFIDES_INSTALL_LIB_DIR=lib",
            "-DFIDES_INSTALL_INCLUDE_DIR=include/fides",
            "-DFIDES_INSTALL_CMAKE_DIR=lib/cmake/fides",
            f"-DFIDES_PYTHON_MODULE_DIR={staging}",
            "-DFIDES_USE_EXTERNAL_FIDES_IR=ON",
            f"-DFidesIR_DIR={self.site / 'fides_ir_libs/lib/cmake/fides_ir'}",
            f"-DADIOS2_DIR={self.site / 'adios2/cmake/adios2'}",
            "-DFIDES_USE_VISKORES=OFF",
            "-DFIDES_ENABLE_PYTHON=ON",
            "-DFIDES_ENABLE_TESTING=OFF",
            "-DFIDES_ENABLE_EXAMPLES=OFF",
        ])
        self.install(build, staging)
        write_libs_package(staging / "fides_io_libs",
                           "Fides: libfides_core, headers and CMake package.",
                           "Fides_DIR", "FidesConfig.cmake", "fides", self.version)
        external = relink(staging, ["fides_io_libs", "fides"], self.site,
                          ["conduit_libs", "adios2", "fides_ir_libs"])
        v = self.version
        wheels = [
            write_wheel(self.dist, "fides-io-libs", v, f"py3-none-{self.plat}", staging,
                        ["fides_io_libs"],
                        [f"fides-ir-libs=={v}", f"conduit-libs=={dep['conduit-libs']}",
                         f"adios2=={dep['adios2']}"], self.license),
            write_wheel(self.dist, "fides-io", v, f"{python_tag(self.python)}-{self.plat}", staging,
                        ["fides"],
                        [f"fides-io-libs=={v}", f"fides-ir=={v}", f"conduit=={dep['conduit']}",
                         f"adios2=={dep['adios2']}", "numpy"], self.license),
        ]
        self.check(wheels, external)
        pip_install(self.python, wheels)
        return wheels

    def stage_mpi(self, base_wheels):
        if not self.args.mpi:
            return []
        if not IS_MAC:
            sys.exit("prototype: fides-io-mpi is macOS only so far (the adios2-mpi wheel "
                     "on PyPI is one MPICH-ABI build, laid out unlike the prototype's)")
        combined = self.root / "staging-mpi"
        if combined.exists():
            shutil.rmtree(combined)
        adios2_mpi = None
        for spec in self.args.mpi:
            abi, python = spec.split("=", 1)
            site = site_packages(python)
            # the variant builds on the serial wheels, as a user's venv would hold them
            pip_install(python, base_wheels)
            self.require(site, f"adios2/mpi/{abi}/cmake/adios2", "fides_ir_libs/lib/cmake/fides_ir")
            adios2_mpi = self.deps(python, "adios2-mpi")["adios2-mpi"]
            venv = Path(py_output(python, "import sys; print(sys.prefix)"))
            staging = self.root / f"staging-mpi-{abi}"
            build = self.root / f"build-mpi-{abi}"
            self.cmake(self.repo, build, self.common_cmake(python, site) + [
                f"-DCMAKE_INSTALL_PREFIX={staging / 'fides_io_libs'}",
                f"-DFIDES_INSTALL_LIB_DIR=mpi/{abi}/lib",
                f"-DFIDES_INSTALL_INCLUDE_DIR=mpi/{abi}/include/fides",
                f"-DFIDES_INSTALL_CMAKE_DIR=mpi/{abi}/lib/cmake/fides",
                f"-DFIDES_INSTALL_MPI_VARIANT={abi}",
                f"-DFIDES_PYTHON_MODULE_DIR={staging}",
                f"-DFIDES_PYTHON_MPI_VARIANT={abi}",
                "-DFIDES_USE_EXTERNAL_FIDES_IR=ON",
                f"-DFidesIR_DIR={site / 'fides_ir_libs/lib/cmake/fides_ir'}",
                f"-DADIOS2_DIR={site / 'adios2/mpi' / abi / 'cmake/adios2'}",
                f"-DMPI_C_COMPILER={venv / 'bin/mpicc'}",
                f"-DMPI_CXX_COMPILER={venv / 'bin/mpicxx'}",
                "-DFIDES_USE_VISKORES=OFF",
                "-DFIDES_ENABLE_PYTHON=ON",
                "-DFIDES_ENABLE_TESTING=OFF",
                "-DFIDES_ENABLE_EXAMPLES=OFF",
            ])
            self.install(build, staging)
            # only what is this variant's: the serial wheels have the rest
            for rel in (Path("fides_io_libs/mpi") / abi, Path("fides") / f"_{abi}"):
                if not (staging / rel).is_dir():
                    raise RuntimeError(f"{abi}: expected {staging / rel}")
                shutil.copytree(staging / rel, combined / rel, symlinks=True, dirs_exist_ok=True)
            relink(combined, [f"fides_io_libs/mpi/{abi}", f"fides/_{abi}"], site,
                   ["conduit_libs", "adios2", "fides_ir_libs"])
        v = self.version
        return [write_wheel(self.dist, "fides-io-mpi", v, f"{python_tag(self.python)}-{self.plat}",
                            combined, ["fides_io_libs", "fides"],
                            [f"fides-io=={v}", f"adios2-mpi=={adios2_mpi}", "mpi4py>=4.0"],
                            self.license)]


def main():
    ap = argparse.ArgumentParser(description="Build the Fides wheels (prototype, macOS).")
    ap.add_argument("--build-dir", required=True)
    ap.add_argument("--python", default=sys.executable,
                    help="python whose venv has conduit-libs, conduit, adios2, pybind11 and numpy; "
                         "the fides-ir and fides-io wheels get installed into it")
    ap.add_argument("--stages", default="ir,io,mpi", help="comma-separated: ir, io, mpi")
    ap.add_argument("--mpi", action="append", default=[], metavar="ABI=PYTHON",
                    help="an MPI variant for fides-io-mpi: the ABI (mpich, openmpi) and a python "
                         "whose venv has that MPI wheel, mpi4py, pybind11, numpy and the "
                         "conduit-libs, conduit, adios2 and adios2-mpi wheels")
    ap.add_argument("--deployment-target", default="11.0")
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--fresh", action="store_true", help="remove the build trees first")
    ap.add_argument("cmake_args", nargs="*", help="extra -D arguments for every configure")
    args = ap.parse_args()
    if sys.platform not in ("darwin", "linux"):
        sys.exit("prototype: macOS and Linux only")

    b = Build(args)
    stages = args.stages.split(",")
    log(f"fides {b.version} into {b.dist}; build python {b.python}")
    wheels = []
    if "ir" in stages:
        wheels += b.stage_ir()
    if "io" in stages:
        wheels += b.stage_io()
    if "mpi" in stages:
        base = sorted(b.dist.glob(f"fides_i[or]*-{b.version}-*.whl"))
        base = [w for w in base if "_mpi-" not in w.name]
        wheels += b.stage_mpi(base)
    for w in wheels:
        log(f"done: {w}")


if __name__ == "__main__":
    main()
