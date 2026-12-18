# Copyright (c) 2026 D. Nguyen Kien. Part of AdaptOSOP, released under the MIT License (see LICENSE).
"""The commands ``osop`` and ``osop-mcp`` (former names) run ``adaptosop`` and ``adaptosop-mcp``."""
import sys


def _note(new: str):
    print(f"note: '{new.replace('adaptosop', 'osop')}' is now '{new}' (AdaptOSOP 0.22.0); "
          "the old name will be removed in a later version", file=sys.stderr)


def main():
    _note("adaptosop")
    from adaptosop.cli import main as run
    return run()


def mcp_main():
    _note("adaptosop-mcp")
    from adaptosop.mcp_server import main as run
    return run()
