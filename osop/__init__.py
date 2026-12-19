# Copyright (c) 2026 D. Nguyen Kien. Part of AdaptOSOP, released under the MIT License (see LICENSE).
"""Former name of AdaptOSOP (before 0.22.0), kept so that existing scripts keep working.

``import osop`` and ``import osop.<module>`` give the modules of ``adaptosop`` (the same module
objects, not copies) and warn once. Use ``import adaptosop`` in new code."""
import importlib
import importlib.abc
import importlib.util
import sys
import warnings

warnings.warn("the package 'osop' was renamed 'adaptosop' in 0.22.0; use 'import adaptosop' "
              "('osop' will be removed in a later version)", FutureWarning, stacklevel=2)


class _Alias(importlib.abc.MetaPathFinder, importlib.abc.Loader):
    """Resolves ``osop.X`` to the module ``adaptosop.X``."""

    def __init__(self):
        self._specs = {}

    def find_spec(self, name, path=None, target=None):
        if name.startswith("osop.") and name != "osop.__main__":   # __main__: python -m osop
            return importlib.util.spec_from_loader(name, self)
        return None

    def create_module(self, spec):
        mod = importlib.import_module("adaptosop" + spec.name[len("osop"):])
        self._specs[spec.name] = mod.__spec__
        return mod

    def exec_module(self, module):
        # the import system set __spec__ to the alias spec: give the module its own back
        module.__spec__ = self._specs.pop(module.__spec__.name, module.__spec__)


if not any(isinstance(f, _Alias) for f in sys.meta_path):
    sys.meta_path.insert(0, _Alias())

from adaptosop import *  # noqa: E402,F401,F403
from adaptosop import __version__, about, about_text  # noqa: E402,F401
