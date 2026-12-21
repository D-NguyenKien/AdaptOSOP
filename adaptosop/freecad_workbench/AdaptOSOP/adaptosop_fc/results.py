# Copyright (c) 2026 D. Nguyen Kien. Part of AdaptOSOP, released under the MIT License (see LICENSE).
"""Results of a run in FreeCAD: results.vtu as a FEM post-processing pipeline with ready-made views.

The pipeline (``<study> results``) reads ``results.vtu`` and holds four filters:

* ``Design``: the material with nodal density above 0.5 (the optimized part), coloured by the
  von Mises stress of the solid material; shown after the run;
* ``Deformed``: the design on the displaced nodes, magnified to 10 % of the part size;
* ``Section``: the design cut by a plane through the centre of the part (normal along x);
* ``Line``: the values along the longest diagonal of the part (Plot in its task panel).

The views need the FEM workbench with VTK; :func:`available` says whether it is there.
"""
import json
import os

import FreeCAD as App

STRESS = ("von_mises_solid_nodal", "von_mises_nodal", "displacement")
FILTERS = ("Design", "Deformed", "Section", "Line")
THRESHOLD = 0.5


def available(doc) -> str:
    """'' if FEM post-processing (VTK) is available, else the reason it is not."""
    try:
        import Fem  # noqa: F401
    except ImportError as e:                      # FreeCAD without the FEM module
        return f"the FEM module of FreeCAD is missing ({e})"
    if "Fem::FemPostPipeline" not in doc.supportedTypes():
        return "this FreeCAD is built without VTK (no FEM post-processing)"
    return ""


def point_fields(path) -> list:
    """Names of the point data arrays of a VTU file (read from its XML header)."""
    names, inside = [], False
    with open(path, "rb") as f:
        for raw in f:
            line = raw.decode("latin-1")
            if "<PointData" in line:
                inside = True
            if inside and "<DataArray" in line and 'Name="' in line:
                names.append(line.split('Name="', 1)[1].split('"', 1)[0])
            if "</PointData" in line or "<CellData" in line or "<Points" in line:
                if inside:
                    break
    return names


def stress_field(fields) -> str:
    for name in STRESS:
        if name in fields:
            return name
    return fields[0] if fields else ""


def summary_lines(result_dir) -> list:
    """Max and 99th percentile von Mises stress and the largest displacement, from results.json."""
    path = os.path.join(result_dir, "results.json")
    if not os.path.exists(path):
        return []
    with open(path) as f:
        r = json.load(f)
    r = r.get("results", r)
    out = []
    if r.get("max_von_mises_solid") is not None:
        out.append(f"max. von Mises stress of the design: {r['max_von_mises_solid']:.4g} MPa"
                   + (f" (99th percentile {r['von_mises_solid_p99']:.4g} MPa)" if r.get("von_mises_solid_p99") else ""))
    if r.get("max_displacement") is not None:
        out.append(f"largest displacement: {r['max_displacement']:.4g} mm")
    spots = r.get("stress_hot_spots") or []
    at = [s for s in spots if s.get("near", "free") != "free"]
    if at:
        out.append(f"{len(at)} stress hot spot(s) next to supports / loads (see the AdaptOSOP log)")
    return out


def _bounds(path):
    """Bounding box (xmin, xmax, ymin, ymax, zmin, zmax) of the points of a VTU file."""
    try:
        from vtkmodules.vtkIOXML import vtkXMLUnstructuredGridReader
        r = vtkXMLUnstructuredGridReader()
        r.SetFileName(path)
        r.Update()
        return r.GetOutput().GetBounds()
    except Exception:                             # noqa: BLE001 - no VTK in Python: the part box
        return None


def _set(obj, **values):
    for k, v in values.items():
        if k in obj.PropertiesList:
            try:
                setattr(obj, k, v)
            except Exception:                     # noqa: BLE001 - a property of another FreeCAD version
                pass


def load(study, result_dir):
    """Create (or refresh) the results pipeline of the study from result_dir/results.vtu."""
    vtu = os.path.join(result_dir, "results.vtu")
    if not os.path.exists(vtu):
        return None
    why = available(study.Document)
    if why:
        raise RuntimeError(f"Results not shown in FreeCAD: {why}. Open {vtu} in ParaView, or "
                           "results.html in a browser.")
    doc = study.Document
    old = getattr(study, "Results", None)
    if old is not None:
        _remove_tree(doc, old)
    pipe = doc.addObject("Fem::FemPostPipeline", "AdaptOSOP_Results")
    pipe.Label = f"{study.Label} results"
    pipe.read(vtu)
    pipe.addProperty("App::PropertyPath", "AdaptOsopFile", "AdaptOSOP", "The results file of the run", 1)
    pipe.AdaptOsopFile = vtu
    fields = point_fields(vtu)
    stress = stress_field(fields)
    b = _bounds(vtu)
    if b is None and study.Part is not None:
        bb = study.Part.Shape.BoundBox
        b = (bb.XMin, bb.XMax, bb.YMin, bb.YMax, bb.ZMin, bb.ZMax)
    b = b or (0, 1, 0, 1, 0, 1)
    lo, hi = App.Vector(b[0], b[2], b[4]), App.Vector(b[1], b[3], b[5])
    centre, size = (lo + hi) * 0.5, (hi - lo).Length

    plane = doc.addObject("Fem::FemPostPlaneFunction", "SectionPlane")
    _set(plane, PlaneOrigin=centre, PlaneNormal=App.Vector(1, 0, 0), Origin=centre, Normal=App.Vector(1, 0, 0))
    _attach_function(pipe, plane)

    design = doc.addObject("Fem::FemPostScalarClipFilter", "Design")
    pipe.addObject(design)
    doc.recompute()
    if "density_nodal" in fields:
        _set(design, Scalars="density_nodal", Value=THRESHOLD, InsideOut=False)
    design.Label = f"Design (density > {THRESHOLD})" if "density_nodal" in fields else "Model"
    # the other views start from the design: a parallel branch after it (FreeCAD 1.1 and later),
    # or each filter's Input (FreeCAD 1.0)
    holder = pipe
    if "Fem::FemPostBranchFilter" in doc.supportedTypes():
        holder = doc.addObject("Fem::FemPostBranchFilter", "Views")
        pipe.addObject(holder)
        _set(holder, Mode="Parallel")
        holder.Label = "Views of the design"

    warp = doc.addObject("Fem::FemPostWarpVectorFilter", "Deformed")
    holder.addObject(warp)
    section = doc.addObject("Fem::FemPostClipFilter", "Section")
    holder.addObject(section)
    _set(section, Function=plane, CutCells=True)
    line = doc.addObject("Fem::FemPostDataAlongLineFilter", "Line")
    holder.addObject(line)
    _set(line, Point1=lo, Point2=hi, Resolution=200)
    if holder is pipe:
        for f in (warp, section, line):
            _link_input(f, design)
    doc.recompute()
    dmax = _max_displacement(result_dir)
    if "displacement" in fields:
        _set(warp, Vector="displacement", Factor=0.1 * size / (dmax * warp_scale(doc)) if dmax else 1.0)
    if stress:
        _set(line, PlotData=stress)
    doc.recompute()
    study.Results = pipe
    _style(study, pipe, stress)
    return pipe


def pipe_file(pipe) -> str:
    """The results.vtu a results pipeline was read from ('' if unknown)."""
    return getattr(pipe, "AdaptOsopFile", "") or ""


def _tree(obj) -> list:
    """The object and everything in its groups (filters, branches, functions), children first."""
    out = []
    for o in list(getattr(obj, "Group", None) or []):
        out += _tree(o)
    return out + [obj]


def _remove_tree(doc, obj):
    for o in _tree(obj):
        if doc.getObject(o.Name) is not None:
            doc.removeObject(o.Name)


def views(pipe) -> dict:
    """The filters of a results pipeline by name (Design, Deformed, Section, Line)."""
    return {o.Name.rstrip("0123456789"): o for o in _tree(pipe)[:-1]}


_WARP_SCALE = []
_UNIT_TET = """<?xml version="1.0"?>
<VTKFile type="UnstructuredGrid" version="0.1" byte_order="LittleEndian">
<UnstructuredGrid><Piece NumberOfPoints="4" NumberOfCells="1">
<PointData><DataArray type="Float64" Name="displacement" NumberOfComponents="3" format="ascii">
1 0 0 1 0 0 1 0 0 1 0 0</DataArray></PointData>
<Points><DataArray type="Float64" NumberOfComponents="3" format="ascii">0 0 0 1 0 0 0 1 0 0 0 1</DataArray></Points>
<Cells><DataArray type="Int64" Name="connectivity" format="ascii">0 1 2 3</DataArray>
<DataArray type="Int64" Name="offsets" format="ascii">4</DataArray>
<DataArray type="UInt8" Name="types" format="ascii">10</DataArray></Cells>
</Piece></UnstructuredGrid></VTKFile>
"""


def warp_scale(doc) -> float:
    """How far the warp filter of this FreeCAD moves a node per unit of the displacement field at
    factor 1 (FreeCAD 26 takes the field in metres and the model in mm: 1000). Measured once on a
    one-element model; 1 if it cannot be measured."""
    if _WARP_SCALE:
        return _WARP_SCALE[0]
    import tempfile
    scale, objs = 1.0, []
    try:
        with tempfile.TemporaryDirectory() as tmp:
            src, out = os.path.join(tmp, "tet.vtu"), os.path.join(tmp, "warped.vtu")
            with open(src, "w") as f:
                f.write(_UNIT_TET)
            pipe = doc.addObject("Fem::FemPostPipeline", "AdaptOSOP_WarpCheck")
            objs.append(pipe)
            pipe.read(src)
            warp = doc.addObject("Fem::FemPostWarpVectorFilter", "AdaptOSOP_WarpCheckFilter")
            objs.insert(0, warp)
            pipe.addObject(warp)
            doc.recompute()
            warp.Vector, warp.Factor = "displacement", 1.0
            doc.recompute()
            warp.writeVTK(out)
            from vtkmodules.vtkIOXML import vtkXMLUnstructuredGridReader
            r = vtkXMLUnstructuredGridReader()
            r.SetFileName(out)
            r.Update()
            g = r.GetOutput()
            moved = g.GetPoint(0)[0] if g.GetNumberOfPoints() else 0.0   # node (0,0,0) with u = (1,0,0)
            if moved > 0:
                scale = moved
    except Exception:                             # noqa: BLE001 - keep 1
        scale = 1.0
    for o in objs:
        if doc.getObject(o.Name) is not None:
            doc.removeObject(o.Name)
    _WARP_SCALE.append(scale)
    return scale


def _max_displacement(result_dir):
    try:
        with open(os.path.join(result_dir, "results.json")) as f:
            r = json.load(f)
        return float(r.get("results", r).get("max_displacement") or 0.0)
    except (OSError, ValueError):
        return 0.0


def _attach_function(pipe, fn):
    """Put a plane function in the pipeline's function provider (where this FreeCAD has one)."""
    try:
        prov = pipe.Document.addObject("Fem::FemPostFunctionProvider", "Functions")
        pipe.addObject(prov)
        prov.addObject(fn)
    except Exception:                             # noqa: BLE001 - the plane still works as a free object
        pass


def _link_input(flt, source):
    """Make ``flt`` read the output of ``source`` (Input property; FreeCAD 1.x serial mode)."""
    if "Input" in flt.PropertiesList:
        try:
            flt.Input = source
        except Exception:                         # noqa: BLE001
            pass


def _style(study, pipe, stress):
    """Colours and visibility in the GUI: the design coloured by stress, the rest hidden."""
    if not App.GuiUp:
        return
    import FreeCADGui as Gui
    Gui.updateGui()                               # the view providers list the fields of the data
    for name, o in views(pipe).items():
        vo = getattr(o, "ViewObject", None)
        if vo is None or not hasattr(vo, "Visibility"):
            continue
        vo.Visibility = name == "Design"
        _set(vo, DisplayMode="Surface")
    colour(views(pipe).get("Design"), stress)
    pipe.ViewObject.Visibility = False
    if study.Part is not None:
        study.Part.ViewObject.Visibility = False
    if getattr(study, "Design", None) is not None:
        study.Design.ViewObject.Visibility = False


def colour(obj, field):
    """Colour a shown filter by a field (its view provider lists the fields once it has data)."""
    if obj is None or not field or not App.GuiUp:
        return
    import FreeCADGui as Gui
    Gui.updateGui()
    vo = obj.ViewObject
    if "Field" in vo.PropertiesList and field in vo.getEnumerationsOfProperty("Field"):
        vo.Field = "None"                         # a fresh choice also resets the colour bar range
        Gui.updateGui()
        vo.Field = field


VIEWS = {"stress": "Design", "threshold": "Design", "deformed": "Deformed", "section": "Section", "line": "Line"}


def show(study, view):
    """Show one preset view of the results: stress, deformed, section, line, threshold."""
    pipe = getattr(study, "Results", None)
    if pipe is None:
        raise RuntimeError("No results in FreeCAD yet: run the study (with ImportResults on).")
    by = views(pipe)
    target = by.get(VIEWS[view])
    if target is None:
        raise RuntimeError(f"The results pipeline has no '{VIEWS[view]}' filter: run the study again.")
    if App.GuiUp:
        import FreeCADGui as Gui
        for name, o in by.items():
            vo = getattr(o, "ViewObject", None)
            if vo is not None and hasattr(vo, "Visibility") and name in ("Design", "Deformed", "Section", "Line"):
                vo.Visibility = o == target
        f = pipe_file(pipe)
        field = stress_field(point_fields(f)) if os.path.exists(f) else STRESS[0]
        if view in ("threshold", "section", "line"):
            Gui.ActiveDocument.setEdit(target.Name)
        else:
            Gui.SendMsgToActiveView("ViewFit")
        colour(target, field)
    return target
