# Copyright (c) 2026 D. Nguyen Kien. Part of AdaptOSOP, released under the MIT License (see LICENSE).
"""Import of Gmsh with a clear message when its system libraries are missing.

The Gmsh wheel from PyPI links to graphics libraries of the operating system (OpenGL/GLU, X11),
which pip does not install; on Linux servers, containers and CI they are often absent and
``import gmsh`` fails with e.g. ``OSError: libGLU.so.1: cannot open shared object file``."""
import sys

LINUX_PACKAGES = ("libglu1-mesa libxcursor1 libxinerama1 libxft2 libxrender1 libxfixes3 libgl1")


def missing_libraries_message(exc: BaseException) -> str:
    lines = [f"Gmsh (used by AdaptOSOP for geometry and meshing) cannot be loaded: {exc}",
             "The Gmsh package from PyPI needs graphics libraries of the operating system, which pip does "
             "not install (even without a display)."]
    if sys.platform.startswith("linux"):
        lines += ["Install them, then run the command again:",
                  f"  Ubuntu/Debian:  sudo apt-get install -y {LINUX_PACKAGES}",
                  "  Fedora/RHEL:    sudo dnf install -y mesa-libGLU libXcursor libXinerama libXft libXrender "
                  "libXfixes mesa-libGL",
                  "  conda:          conda install -c conda-forge gmsh python-gmsh"]
    else:
        lines += ["Reinstall Gmsh (pip install --force-reinstall gmsh) or install it with conda "
                  "(conda install -c conda-forge gmsh python-gmsh)."]
    return "\n".join(lines)


try:
    import gmsh  # noqa: E402
except OSError as _exc:                     # a shared library of the Gmsh wheel is missing
    raise ImportError(missing_libraries_message(_exc)) from _exc

__all__ = ["gmsh", "missing_libraries_message", "LINUX_PACKAGES"]
