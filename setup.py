import os
import sys
from setuptools import Extension, setup
import pybind11


def find_htslib():
    inc_dirs = [pybind11.get_include(), "src/chiasm_core"]
    lib_dirs = []
    for prefix in [os.environ.get("CONDA_PREFIX"), sys.prefix, "/usr/local", "/usr"]:
        if not prefix:
            continue
        inc = os.path.join(prefix, "include")
        lib = os.path.join(prefix, "lib")
        if os.path.exists(os.path.join(inc, "htslib", "sam.h")):
            if inc not in inc_dirs:
                inc_dirs.append(inc)
            if os.path.isdir(lib) and lib not in lib_dirs:
                lib_dirs.append(lib)
    return inc_dirs, lib_dirs


inc_dirs, lib_dirs = find_htslib()
extra_compile_args = ["-std=c++20", "-O3", "-fopenmp"]
extra_link_args = ["-fopenmp"]
if sys.platform.startswith("linux"):
    for ld in lib_dirs:
        extra_link_args.append(f"-Wl,-rpath,{ld}")

ext_modules = [
    Extension(
        "chiasm._core",
        sources=["src/chiasm_core/bindings.cpp"],
        include_dirs=inc_dirs,
        library_dirs=lib_dirs,
        libraries=["hts", "z", "m", "pthread"],
        extra_compile_args=extra_compile_args,
        extra_link_args=extra_link_args,
        language="c++",
    )
]

setup(ext_modules=ext_modules)
