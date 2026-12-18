# Copyright (c) 2026 D. Nguyen Kien. Part of AdaptOSOP, released under the MIT License (see LICENSE).
"""Build hook only (the metadata is in pyproject.toml): the wheel carries the example projects
of ``examples/`` as ``adaptosop/_examples``, so that ``adaptosop examples`` and the MCP server
find them in an installation from PyPI."""
import os
import shutil

from setuptools import setup
from setuptools.command.build_py import build_py

HERE = os.path.dirname(os.path.abspath(__file__))


class BuildPyWithExamples(build_py):
    def run(self):
        super().run()
        src = os.path.join(HERE, "examples")
        if os.path.isdir(src):
            dst = os.path.join(self.build_lib, "adaptosop", "_examples")
            shutil.rmtree(dst, ignore_errors=True)
            shutil.copytree(src, dst, ignore=shutil.ignore_patterns("__pycache__", "*.pyc", "make_*.py"))


setup(cmdclass={"build_py": BuildPyWithExamples})
