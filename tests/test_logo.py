# Copyright (c) 2026 D. Nguyen Kien. Part of AdaptOSOP, released under the MIT License (see LICENSE).
"""The AdaptOSOP logo: shipped with the package, used as the favicon of results.html and as the
FreeCAD workbench icon."""
import base64
import os

import adaptosop
from adaptosop import report_html

PKG = os.path.dirname(adaptosop.__file__)


def test_logo_files_in_package():
    for name in ("adaptosop-icon-64.png", "adaptosop-icon.svg"):
        assert os.path.getsize(os.path.join(PKG, "assets", name)) > 100
    wb = os.path.join(PKG, "freecad_workbench", "AdaptOSOP", "Resources", "icons", "adaptosop.svg")
    with open(wb) as f, open(os.path.join(PKG, "assets", "adaptosop-icon.svg")) as g:
        assert f.read() == g.read()


def test_results_html_favicon():
    uri = report_html._favicon()
    assert uri.startswith("data:image/png;base64,")
    assert base64.b64decode(uri.split(",", 1)[1])[:8] == b"\x89PNG\r\n\x1a\n"
    assert '<link rel="icon" type="image/png" href="__FAVICON__">' in report_html._TEMPLATE
