# Copyright (c) 2026 D. Nguyen Kien. Part of AdaptOSOP, released under the MIT License (see LICENSE).
"""Document objects of the AdaptOSOP workbench: a study (a group) with supports and loads.

Units: FreeCAD's model units, i.e. mm, N and MPa (N/mm^2); the density in t/mm^3.
"""
import os

import FreeCAD as App

ICONS = os.path.join(os.path.dirname(os.path.dirname(__file__)), "Resources", "icons")


def icon(name):
    return os.path.join(ICONS, name + ".svg")


class _Proxy:
    """Common part of the proxies (no state to save: everything is in properties)."""

    def __init__(self, obj):
        obj.Proxy = self

    def dumps(self):
        return None

    def loads(self, state):
        return None

    __getstate__ = dumps

    def __setstate__(self, state):
        return None

    def execute(self, obj):
        pass


class Study(_Proxy):
    TYPE = "AdaptOSOP::Study"

    def __init__(self, obj):
        super().__init__(obj)
        add = obj.addProperty
        add("App::PropertyString", "AdaptOsopType", "Base", "AdaptOSOP object type", 4).AdaptOsopType = self.TYPE
        add("App::PropertyLink", "Part", "Study", "The solid to optimize (its whole volume is the design space)")
        add("App::PropertyEnumeration", "Problem", "Study", "What to optimize")
        obj.Problem = ["compliance", "compliance_stress", "volume_stress"]
        add("App::PropertyFloat", "VolumeFraction", "Study", "Allowed fraction of the volume (compliance problems)")
        obj.VolumeFraction = 0.3
        add("App::PropertyFloat", "StressLimit", "Study", "Von Mises stress limit in MPa (stress problems)")
        add("App::PropertyFloat", "YoungsModulus", "Material", "Young's modulus in MPa")
        obj.YoungsModulus = 210000.0
        add("App::PropertyFloat", "PoissonRatio", "Material", "Poisson's ratio")
        obj.PoissonRatio = 0.3
        add("App::PropertyFloat", "Density", "Material", "Density in t/mm^3 (optional, 7.85e-9 for steel)")
        add("App::PropertyLength", "MeshSize", "Mesh", "Element size; the adaptive mesh refines to half of it")
        add("App::PropertyLength", "FilterRadius", "Optimization", "Smallest member size scale (0: 2 x mesh size)")
        add("App::PropertyEnumeration", "Method", "Optimization", "Optimizer (auto: SIMP, or MMA with a stress limit)")
        obj.Method = ["auto", "simp", "mma", "gcmma", "ipopt"]
        add("App::PropertyInteger", "MaxIterations", "Optimization", "Iterations (SIMP)")
        obj.MaxIterations = 100
        add("App::PropertyBool", "AdaptiveMesh", "Optimization", "Adaptive mesh (refined along the design boundary)")
        obj.AdaptiveMesh = True
        add("App::PropertyBool", "ImportDesign", "Result", "Import the optimized design (STEP) after the run")
        obj.ImportDesign = True
        self.add_result_properties(obj)
        add("App::PropertyPath", "WorkingDirectory", "Result", "Folder for the run (empty: next to the document)")
        add("App::PropertyString", "Status", "Result", "State of the last run", 1)
        add("App::PropertyStringList", "Summary", "Result", "Results of the last run", 1)
        add("App::PropertyLink", "Design", "Result", "The imported design", 1)

    @staticmethod
    def add_result_properties(obj):
        """Properties added in 0.23 and later (also added to studies of older documents when they are
        opened)."""
        if "ImportResults" not in obj.PropertiesList:
            obj.addProperty("App::PropertyBool", "ImportResults", "Result",
                            "Show the stress and displacement of the design (FEM results pipeline) after the run")
            obj.ImportResults = True
        if "Results" not in obj.PropertiesList:
            obj.addProperty("App::PropertyLink", "Results", "Result", "The results pipeline of the last run", 1)
        if "VerySmooth" not in obj.PropertiesList:       # added in 0.24
            obj.addProperty("App::PropertyBool", "VerySmooth", "Result",
                            "Also write a very smooth design (design_smooth.step / .stl) for 3D printing and "
                            "assembly CAD, and import it (takes a few minutes more)")
            obj.VerySmooth = False

    def onDocumentRestored(self, obj):
        obj.Proxy = self
        self.add_result_properties(obj)


class _FacesProxy(_Proxy):
    """Supports and loads show their faces (a compound of copies) in the 3D view."""

    def execute(self, obj):
        import Part
        faces = []
        for link, subs in obj.References:
            for sname in subs:
                if sname.startswith("Face"):
                    faces.append(link.Shape.getElement(sname).copy())
        obj.Shape = Part.makeCompound(faces) if faces else Part.Shape()


class Support(_FacesProxy):
    TYPE = "AdaptOSOP::Support"

    def __init__(self, obj):
        super().__init__(obj)
        add = obj.addProperty
        add("App::PropertyString", "AdaptOsopType", "Base", "AdaptOSOP object type", 4).AdaptOsopType = self.TYPE
        add("App::PropertyLinkSubList", "References", "Support", "Faces held by the support")
        add("App::PropertyBool", "FixX", "Support", "Hold the x direction")
        add("App::PropertyBool", "FixY", "Support", "Hold the y direction")
        add("App::PropertyBool", "FixZ", "Support", "Hold the z direction")
        obj.FixX = obj.FixY = obj.FixZ = True


class Load(_FacesProxy):
    TYPE = "AdaptOSOP::Load"

    def __init__(self, obj):
        super().__init__(obj)
        add = obj.addProperty
        add("App::PropertyString", "AdaptOsopType", "Base", "AdaptOSOP object type", 4).AdaptOsopType = self.TYPE
        add("App::PropertyLinkSubList", "References", "Load", "Loaded faces")
        add("App::PropertyEnumeration", "LoadType", "Load", "Total force, or pressure normal to the faces")
        obj.LoadType = ["Force", "Pressure"]
        add("App::PropertyVector", "Force", "Load", "Total force in N, spread over the faces by area")
        obj.Force = App.Vector(0, 0, -1000)
        add("App::PropertyFloat", "Pressure", "Load", "Pressure in MPa, positive into the part")


class ViewProvider:
    def __init__(self, vobj, name):
        vobj.Proxy = self
        self.name = name

    def attach(self, vobj):
        self.Object = vobj.Object

    def getIcon(self):
        return icon(getattr(self, "name", "adaptosop"))

    def dumps(self):
        return {"name": self.name}

    def loads(self, state):
        self.name = (state or {}).get("name", "adaptosop")

    __getstate__ = dumps

    def __setstate__(self, state):
        self.loads(state)

    def claimChildren(self):
        return list(getattr(self.Object, "Group", []))


def kind(obj) -> str:
    return getattr(obj, "AdaptOsopType", "") if obj is not None else ""


def _make(doc, cls, typ, name, icon_name):
    obj = doc.addObject(typ, name)
    cls(obj)
    if App.GuiUp:
        ViewProvider(obj.ViewObject, icon_name)
    return obj


def make_study(part, doc=None):
    doc = doc or part.Document
    obj = _make(doc, Study, "App::DocumentObjectGroupPython", "AdaptOSOP_Study", "study")
    obj.Part = part
    bb = part.Shape.BoundBox
    size = bb.DiagonalLength / 30.0
    obj.MeshSize = float(f"{size:.2g}")
    return obj


def _faces_object(study, cls, name, color, refs):
    obj = _make(study.Document, cls, "Part::FeaturePython", name, name.lower())
    obj.References = refs
    study.addObject(obj)
    obj.recompute()
    if App.GuiUp:                       # outlines of the faces, thick and coloured
        vo = obj.ViewObject
        vo.DisplayMode = "Wireframe"
        vo.LineColor = color
        vo.PointColor = color
        vo.LineWidth = 4
    return obj


def make_support(study, refs):
    return _faces_object(study, Support, "Support", (0.15, 0.6, 0.2), refs)


def make_load(study, refs):
    return _faces_object(study, Load, "Load", (0.85, 0.15, 0.15), refs)


def studies(doc):
    return [o for o in doc.Objects if kind(o) == Study.TYPE]


def study_of(obj):
    for p in obj.InList:
        if kind(p) == Study.TYPE:
            return p
    return None
