# AdaptOSOP - Adaptive Open Structural Optimization Platform
# Copyright (c) 2026 D. Nguyen Kien. Released under the MIT License (see LICENSE).
# School of Mechanical and Automotive Engineering, Hanoi University of Industry (HaUI), Hanoi, Vietnam.
"""AdaptOSOP - Adaptive Open Structural Optimization Platform.

CAD -> Mesh -> FEM -> Optimization -> Adaptive Mesh -> Results. Called OSOP before 0.22.0.
"""

__version__ = "0.22.1.dev0"
__author__ = "D. Nguyen Kien"
__affiliation__ = ("School of Mechanical and Automotive Engineering, "
                   "Hanoi University of Industry (HaUI), Hanoi, Vietnam")
__email__ = "d.nguyenkien@haui.edu.vn, nkdung@hotmail.com"
__copyright__ = "Copyright (c) 2026 D. Nguyen Kien"
__license__ = "MIT"


def about_text() -> str:
    """The software, author and copyright notice, as a string."""
    return (f"AdaptOSOP {__version__} - Adaptive Open Structural Optimization Platform\n"
            f"Author : {__author__}\n"
            f"         {__affiliation__}\n"
            f"Email  : {__email__.replace(', ', ' or ')}\n"
            f"{__copyright__}. Released under the {__license__} License.\n"
            "The copyright belongs to the author, who is currently working at HaUI.")


def about() -> None:
    """Print the software, author and copyright notice (``about_text()`` returns it)."""
    print(about_text())
