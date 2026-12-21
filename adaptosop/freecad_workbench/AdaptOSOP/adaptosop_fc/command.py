# Copyright (c) 2026 D. Nguyen Kien. Part of AdaptOSOP, released under the MIT License (see LICENSE).
"""Split the AdaptOSOP command set by the user (no FreeCAD import, so it can be tested alone)."""
from __future__ import annotations

import os
import shlex
import sys


def split_command(cmd: str, windows: bool | None = None) -> list:
    """The command as a list of arguments.

    A setting that names an existing file is one argument, whatever it contains (spaces, and on
    Windows backslashes, which POSIX splitting would remove). Otherwise the setting is split like
    a shell command line: on Windows without treating backslashes as escapes, with double quotes
    around arguments that contain spaces (``"C:\\Program Files\\Python312\\python.exe" -m adaptosop``).
    """
    cmd = cmd.strip()
    windows = sys.platform.startswith("win") if windows is None else windows
    if os.path.isfile(cmd.strip('"')):
        return [cmd.strip('"')]
    if not windows:
        return shlex.split(cmd)
    parts = shlex.split(cmd, posix=False)
    return [p[1:-1] if len(p) >= 2 and p[0] == p[-1] and p[0] in "\"'" else p for p in parts]
