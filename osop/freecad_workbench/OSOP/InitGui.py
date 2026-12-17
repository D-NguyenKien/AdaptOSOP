# Copyright (c) 2026 D. Nguyen Kien. Part of OSOP, released under the MIT License (see LICENSE).
"""OSOP workbench: topology optimization of a FreeCAD solid with OSOP."""
import os

import FreeCADGui as Gui


class OSOPWorkbench(Gui.Workbench):
    MenuText = "OSOP"
    ToolTip = "Topology optimization with OSOP (Open Structural Optimization Platform)"

    def __init__(self):
        import osop_fc
        self.__class__.Icon = os.path.join(os.path.dirname(osop_fc.__file__), "..", "Resources", "icons", "osop.svg")

    def Initialize(self):
        from osop_fc import commands
        self.appendToolbar("OSOP", commands.TOOLBAR)
        self.appendMenu("OSOP", commands.MENU)

    def Activated(self):
        pass

    def Deactivated(self):
        pass

    def ContextMenu(self, recipient):
        from osop_fc import commands
        self.appendContextMenu("OSOP", commands.TOOLBAR)

    def GetClassName(self):
        return "Gui::PythonWorkbench"


Gui.addWorkbench(OSOPWorkbench())
