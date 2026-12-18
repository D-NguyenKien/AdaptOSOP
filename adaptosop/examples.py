# Copyright (c) 2026 D. Nguyen Kien. Part of AdaptOSOP, released under the MIT License (see LICENSE).
"""The example project files: ``examples/`` of a source checkout, or the copy that an installed
package (from PyPI) carries as ``adaptosop/_examples``."""
from __future__ import annotations

import os
import shutil

HERE = os.path.dirname(os.path.abspath(__file__))


def examples_dir() -> str:
    """Folder with the example projects (``*.json``) and their CAD files (``cad/``)."""
    for d in (os.path.join(os.path.dirname(HERE), "examples"), os.path.join(HERE, "_examples")):
        if os.path.isdir(d):
            return d
    raise FileNotFoundError("the example projects were not found (neither examples/ of a source "
                            "checkout nor the copy in the installed package)")


def copy_examples(dest: str) -> list:
    """Copy the example projects and their CAD files into ``dest`` (created if needed); files that
    exist there are kept. Returns the copied paths."""
    src = examples_dir()
    done = []
    for root, dirs, files in os.walk(src):
        dirs[:] = [d for d in dirs if d != "__pycache__"]
        rel = os.path.relpath(root, src)
        for f in files:
            if f.endswith((".json", ".step", ".stp", ".brep", ".stl")):
                out = os.path.normpath(os.path.join(dest, rel, f))
                if not os.path.exists(out):
                    os.makedirs(os.path.dirname(out), exist_ok=True)
                    shutil.copy2(os.path.join(root, f), out)
                    done.append(out)
    return done
