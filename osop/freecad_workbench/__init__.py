# Copyright (c) 2026 D. Nguyen Kien. Part of OSOP, released under the MIT License (see LICENSE).
"""The OSOP workbench for FreeCAD (folder ``OSOP`` next to this file) and its installation.

``osop freecad install`` links (or copies) the workbench into FreeCAD's user Mod folder; FreeCAD
shows it after a restart. FreeCAD runs OSOP as a separate program, so OSOP does not need to be
installed in FreeCAD's own Python.
"""
from __future__ import annotations

import glob
import os
import shutil
import sys

WORKBENCH = os.path.join(os.path.dirname(os.path.abspath(__file__)), "OSOP")


def user_data_dir() -> str:
    """FreeCAD's user data folder of this platform."""
    if sys.platform.startswith("win"):
        return os.path.join(os.environ.get("APPDATA", os.path.expanduser("~")), "FreeCAD")
    if sys.platform == "darwin":
        return os.path.expanduser("~/Library/Application Support/FreeCAD")
    return os.path.join(os.environ.get("XDG_DATA_HOME", os.path.expanduser("~/.local/share")), "FreeCAD")


def mod_dirs(base: str | None = None) -> list:
    """Mod folders to install into: ``<base>/Mod`` (FreeCAD 1.0) and every versioned
    ``<base>/v*/Mod`` that exists (FreeCAD 1.1 and later keep one folder per version)."""
    base = base or user_data_dir()
    out = [os.path.join(base, "Mod")]
    out += sorted(os.path.join(d, "Mod") for d in glob.glob(os.path.join(base, "v*")) if os.path.isdir(d))
    return out


def install(mod_dir: str | None = None, copy: bool | None = None) -> list:
    """Install the workbench as ``<Mod>/OSOP``; returns the installed paths. ``copy``: copy the
    files instead of a symbolic link (default on Windows). An existing OSOP folder is replaced."""
    copy = sys.platform.startswith("win") if copy is None else copy
    done = []
    for d in ([mod_dir] if mod_dir else mod_dirs()):
        os.makedirs(d, exist_ok=True)
        dst = os.path.join(d, "OSOP")
        if os.path.islink(dst) or os.path.isfile(dst):
            os.remove(dst)
        elif os.path.isdir(dst):
            shutil.rmtree(dst)
        if copy:
            shutil.copytree(WORKBENCH, dst, ignore=shutil.ignore_patterns("__pycache__"))
        else:
            os.symlink(WORKBENCH, dst, target_is_directory=True)
        done.append(dst)
    return done
