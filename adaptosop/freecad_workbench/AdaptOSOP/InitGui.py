# Copyright (c) 2026 D. Nguyen Kien. Part of AdaptOSOP, released under the MIT License (see LICENSE).
"""AdaptOSOP workbench: topology optimization of a FreeCAD solid with AdaptOSOP."""
import os

import FreeCADGui as Gui


class AdaptOSOPWorkbench(Gui.Workbench):
    MenuText = "AdaptOSOP"
    ToolTip = "Topology optimization with AdaptOSOP (Adaptive Open Structural Optimization Platform)"

    def __init__(self):
        import adaptosop_fc
        self.__class__.Icon = os.path.join(os.path.dirname(adaptosop_fc.__file__), "..", "Resources", "icons", "adaptosop.svg")

    def Initialize(self):
        from adaptosop_fc import commands
        self.appendToolbar("AdaptOSOP", commands.TOOLBAR)
        self.appendToolbar("AdaptOSOP results", commands.RESULTS)
        self.appendMenu("AdaptOSOP", commands.MENU)

    def Activated(self):
        pass

    def Deactivated(self):
        pass

    def ContextMenu(self, recipient):
        from adaptosop_fc import commands
        self.appendContextMenu("AdaptOSOP", commands.TOOLBAR)

    def GetClassName(self):
        return "Gui::PythonWorkbench"


Gui.addWorkbench(AdaptOSOPWorkbench())
