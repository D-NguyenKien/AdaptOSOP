# Copyright (c) 2026 D. Nguyen Kien. Part of AdaptOSOP, released under the MIT License (see LICENSE).
"""Parametric CAD geometry built on the OpenCASCADE kernel (through the Gmsh API).

A geometry is described by a JSON-serialisable *spec* dict, e.g.

    {"type": "plate_with_hole", "W": 10, "H": 10, "R": 1, "quarter": True}

so that every project can be rebuilt exactly (reproducibility) and re-meshed
(adaptive refinement).  Each builder creates the OCC model inside an active
Gmsh session and returns named boundary/region groups:

    {"boundaries": {name: [curve/surface tags]}, "regions": {name: [surface/volume tags]}}

CAD files (STEP/IGES/BREP) are imported with {"type": "cad_file", "path": ...};
named groups can then be selected by bounding boxes with spec["groups"].
"""
from __future__ import annotations

import math

from ._gmsh import gmsh
import numpy as np

EPS = 1e-6

BUILDERS = {}


def builder(name):
    def deco(fn):
        BUILDERS[name] = fn
        return fn
    return deco


def _bbox_entities(dim, xmin, ymin, zmin, xmax, ymax, zmax, tol=1e-6):
    return [t for _, t in gmsh.model.getEntitiesInBoundingBox(
        xmin - tol, ymin - tol, zmin - tol, xmax + tol, ymax + tol, zmax + tol, dim)]


def _bbox(dim, tag):
    return gmsh.model.getBoundingBox(dim, tag)


def _curves_on_circle(cx, cy, r, tol=1e-6):
    """Boundary curves lying on a circle of radius r centred at (cx, cy)."""
    out = []
    for _, c in gmsh.model.getEntities(1):
        pts = [gmsh.model.getValue(1, c, [p]) for p in _param_samples(c)]
        if all(abs(math.hypot(p[0] - cx, p[1] - cy) - r) < 1e-4 * max(r, 1) for p in pts):
            out.append(c)
    return out


def _param_samples(c, n=5):
    lo, hi = gmsh.model.getParametrizationBounds(1, c)
    return [lo[0] + (hi[0] - lo[0]) * k / (n - 1) for k in range(n)]


def _split_2d(segments):
    """Cut the boundary of a 2D model at the segments [x0, y0, x1, y1] (OCC fragment), so that
    a patch of an edge becomes a curve of its own that a bbox group can select."""
    occ = gmsh.model.occ
    segs = [(1, occ.addLine(occ.addPoint(x0, y0, 0), occ.addPoint(x1, y1, 0)))
            for x0, y0, x1, y1 in segments]
    if segs:
        occ.synchronize()
        occ.fragment(gmsh.model.getEntities(2), segs)
    occ.synchronize()


@builder("rectangle")
def rectangle(spec):
    """L x H rectangle. ``split``: segments [x0, y0, x1, y1] on its edges that become separate
    boundary pieces (e.g. a heat sink or a load patch in the middle of an edge), to be named with
    a bbox group."""
    L, H = spec["L"], spec["H"]
    gmsh.model.occ.addRectangle(0, 0, 0, L, H)
    _split_2d(spec.get("split", []))
    return {
        "boundaries": {
            "left": _bbox_entities(1, 0, 0, 0, 0, H, 0),
            "right": _bbox_entities(1, L, 0, 0, L, H, 0),
            "bottom": _bbox_entities(1, 0, 0, 0, L, 0, 0),
            "top": _bbox_entities(1, 0, H, 0, L, H, 0),
        },
        "regions": {"domain": [t for _, t in gmsh.model.getEntities(2)]},
    }


@builder("l_bracket")
def l_bracket(spec):
    """L-shaped domain: an L x L square without its upper-right (L - a) x (L - a) corner.

    The classic benchmark of stress-based topology optimization (re-entrant corner at (a, a)).
    Boundaries: 'top' (y = L, 0 <= x <= a), 'right' (x = L, 0 <= y <= a), 'left', 'bottom',
    and the two inner edges 'inner_h' (y = a) and 'inner_v' (x = a). With ``pad`` > 0, a
    pad x pad square at the upper end of the right edge becomes the region 'pad' (e.g. a
    passive solid load introduction) and its right edge the boundary 'load'; the rest of
    the domain is the region 'design'.
    """
    L, a, pad = spec["L"], spec["a"], spec.get("pad", 0.0)
    occ = gmsh.model.occ
    sq = occ.addRectangle(0, 0, 0, L, L)
    cut = occ.addRectangle(a, a, 0, L - a, L - a)
    out, _ = occ.cut([(2, sq)], [(2, cut)])
    regions = {}
    if pad > 0:
        pr = occ.addRectangle(L - pad, a - pad, 0, pad, pad)
        occ.fragment(out, [(2, pr)])
        occ.synchronize()
        pad_s = _bbox_entities(2, L - pad, a - pad, 0, L, a, 0)
        regions = {"pad": pad_s, "design": [t for _, t in gmsh.model.getEntities(2) if t not in pad_s]}
    occ.synchronize()
    b = {
        "top": _bbox_entities(1, 0, L, 0, a, L, 0),
        "right": _bbox_entities(1, L, 0, 0, L, a, 0),
        "left": _bbox_entities(1, 0, 0, 0, 0, L, 0),
        "bottom": _bbox_entities(1, 0, 0, 0, L, 0, 0),
        "inner_h": _bbox_entities(1, a, a, 0, L, a, 0),
        "inner_v": _bbox_entities(1, a, a, 0, a, L, 0),
    }
    if pad > 0:
        b["load"] = _bbox_entities(1, L, a - pad, 0, L, a, 0)
    return {"boundaries": b, "regions": {"domain": [t for _, t in gmsh.model.getEntities(2)], **regions}}


@builder("plate_with_hole")
def plate_with_hole(spec):
    """Plate with a central circular hole; quarter model (symmetry) by default."""
    W, H, R = spec["W"], spec["H"], spec["R"]
    occ = gmsh.model.occ
    if spec.get("quarter", True):
        rect = occ.addRectangle(0, 0, 0, W, H)
        disk = occ.addDisk(0, 0, 0, R, R)
        occ.cut([(2, rect)], [(2, disk)])
        occ.synchronize()
        return {
            "boundaries": {
                "hole": _curves_on_circle(0, 0, R),
                "left": _bbox_entities(1, 0, R, 0, 0, H, 0),
                "bottom": _bbox_entities(1, R, 0, 0, W, 0, 0),
                "right": _bbox_entities(1, W, 0, 0, W, H, 0),
                "top": _bbox_entities(1, 0, H, 0, W, H, 0),
            },
            "regions": {"domain": [t for _, t in gmsh.model.getEntities(2)]},
        }
    rect = occ.addRectangle(-W, -H, 0, 2 * W, 2 * H)
    disk = occ.addDisk(0, 0, 0, R, R)
    occ.cut([(2, rect)], [(2, disk)])
    occ.synchronize()
    return {
        "boundaries": {
            "hole": _curves_on_circle(0, 0, R),
            "left": _bbox_entities(1, -W, -H, 0, -W, H, 0),
            "right": _bbox_entities(1, W, -H, 0, W, H, 0),
            "bottom": _bbox_entities(1, -W, -H, 0, W, -H, 0),
            "top": _bbox_entities(1, -W, H, 0, W, H, 0),
        },
        "regions": {"domain": [t for _, t in gmsh.model.getEntities(2)]},
    }


@builder("ring")
def ring(spec):
    """Quarter of an annulus (thick-walled cylinder in plane strain, pipes, discs) with inner
    radius a and outer radius b; boundaries inner, outer, left (x = 0) and bottom (y = 0)."""
    a, b = spec["a"], spec["b"]
    occ = gmsh.model.occ
    outer = occ.addDisk(0, 0, 0, b, b)
    inner = occ.addDisk(0, 0, 0, a, a)
    box = occ.addRectangle(0, 0, 0, b, b)
    ann, _ = occ.cut([(2, outer)], [(2, inner)])
    occ.intersect(ann, [(2, box)])
    occ.synchronize()
    return {
        "boundaries": {
            "inner": _curves_on_circle(0, 0, a),
            "outer": _curves_on_circle(0, 0, b),
            "left": _bbox_entities(1, 0, a, 0, 0, b, 0),
            "bottom": _bbox_entities(1, a, 0, 0, b, 0, 0),
        },
        "regions": {"domain": [t for _, t in gmsh.model.getEntities(2)]},
    }


def _bracket_holes(spec):
    L, H = spec.get("L", 120.0), spec.get("H", 60.0)
    r = spec.get("r_hole", 5.0)
    a = spec.get("edge", 12.0)
    return L, H, r, [
        ("bolt1", a, a), ("bolt2", a, H - a), ("load", L - a, H / 2),
    ]


@builder("bracket")
def bracket(spec):
    """2D automotive-style bracket: plate with two bolt holes (fixed) and a load hole.

    Solid rings (width `ring`) around the holes are separate non-design regions.
    """
    occ = gmsh.model.occ
    L, H, r, holes = _bracket_holes(spec)
    ring = spec.get("ring", 4.0)
    plate = occ.addRectangle(0, 0, 0, L, H)
    outer_disks = [(2, occ.addDisk(x, y, 0, r + ring, r + ring)) for _, x, y in holes]
    inner_disks = [(2, occ.addDisk(x, y, 0, r, r)) for _, x, y in holes]
    out, _ = occ.fragment([(2, plate)], outer_disks)
    occ.cut(out, inner_disks)
    occ.synchronize()
    rings, design = [], []
    for _, s in gmsh.model.getEntities(2):
        x0, y0, _, x1, y1, _ = _bbox(2, s)
        is_ring = any(abs(x0 - (x - r - ring)) < 1e-4 and abs(x1 - (x + r + ring)) < 1e-4
                      and abs(y0 - (y - r - ring)) < 1e-4 and abs(y1 - (y + r + ring)) < 1e-4
                      for _, x, y in holes)
        (rings if is_ring else design).append(s)
    bnd = {name: _curves_on_circle(x, y, r) for name, x, y in holes}
    bnd["outer"] = (_bbox_entities(1, 0, 0, 0, 0, H, 0) + _bbox_entities(1, L, 0, 0, L, H, 0)
                    + _bbox_entities(1, 0, 0, 0, L, 0, 0) + _bbox_entities(1, 0, H, 0, L, H, 0))
    return {"boundaries": bnd, "regions": {"design": design, "rings": rings}}


@builder("box")
def box(spec):
    L, W, H = spec["L"], spec["W"], spec["H"]
    gmsh.model.occ.addBox(0, 0, 0, L, W, H)
    gmsh.model.occ.synchronize()
    return {
        "boundaries": {
            "xmin": _bbox_entities(2, 0, 0, 0, 0, W, H), "xmax": _bbox_entities(2, L, 0, 0, L, W, H),
            "ymin": _bbox_entities(2, 0, 0, 0, L, 0, H), "ymax": _bbox_entities(2, 0, W, 0, L, W, H),
            "zmin": _bbox_entities(2, 0, 0, 0, L, W, 0), "zmax": _bbox_entities(2, 0, 0, H, L, W, H),
        },
        "regions": {"domain": [t for _, t in gmsh.model.getEntities(3)]},
    }


@builder("l_bracket_3d")
def l_bracket_3d(spec):
    """The L-bracket of 'l_bracket' extruded to thickness T (z from 0 to T).

    Boundaries (faces): 'top', 'right', 'left', 'bottom', 'inner_h', 'inner_v', 'front' (z = 0),
    'back' (z = T); with ``pad`` > 0 also the region 'pad' and the face 'load' as in 2D.
    """
    L, a, pad, T = spec["L"], spec["a"], spec.get("pad", 0.0), spec.get("T", 10.0)
    occ = gmsh.model.occ
    sq = occ.addBox(0, 0, 0, L, L, T)
    cut = occ.addBox(a, a, -1, L - a + 1, L - a + 1, T + 2)
    out, _ = occ.cut([(3, sq)], [(3, cut)])
    regions = {}
    if pad > 0:
        pb = occ.addBox(L - pad, a - pad, 0, pad, pad, T)
        occ.fragment(out, [(3, pb)])
        occ.synchronize()
        pad_v = _bbox_entities(3, L - pad, a - pad, 0, L, a, T)
        regions = {"pad": pad_v, "design": [t for _, t in gmsh.model.getEntities(3) if t not in pad_v]}
    occ.synchronize()
    b = {
        "top": _bbox_entities(2, 0, L, 0, a, L, T),
        "right": _bbox_entities(2, L, 0, 0, L, a, T),
        "left": _bbox_entities(2, 0, 0, 0, 0, L, T),
        "bottom": _bbox_entities(2, 0, 0, 0, L, 0, T),
        "inner_h": _bbox_entities(2, a, a, 0, L, a, T),
        "inner_v": _bbox_entities(2, a, a, 0, a, L, T),
        "front": _bbox_entities(2, 0, 0, 0, L, L, 0),
        "back": _bbox_entities(2, 0, 0, T, L, L, T),
    }
    if pad > 0:
        b["load"] = _bbox_entities(2, L, a - pad, 0, L, a, T)
    return {"boundaries": b, "regions": {"domain": [t for _, t in gmsh.model.getEntities(3)], **regions}}


@builder("bracket3d")
def bracket3d(spec):
    """Extruded (plate) version of the bracket with cylindrical bolt holes."""
    occ = gmsh.model.occ
    L, H, r, holes = _bracket_holes(spec)
    T = spec.get("T", 8.0)
    plate = occ.addBox(0, 0, 0, L, H, T)
    cyls = [(3, occ.addCylinder(x, y, -1, 0, 0, T + 2, r)) for _, x, y in holes]
    occ.cut([(3, plate)], cyls)
    occ.synchronize()
    bnd = {}
    for name, x, y in holes:
        bnd[name] = [s for s in _bbox_entities(2, x - r, y - r, 0, x + r, y + r, T)
                     if _bbox(2, s)[2] < EPS and _bbox(2, s)[5] > T - EPS]
    return {"boundaries": bnd, "regions": {"domain": [t for _, t in gmsh.model.getEntities(3)]}}


@builder("plate_with_hole_3d")
def plate_with_hole_3d(spec):
    """Quarter plate with a cylindrical hole, extruded to thickness T (3D)."""
    W, H, R, T = spec["W"], spec["H"], spec["R"], spec.get("T", 1.0)
    occ = gmsh.model.occ
    plate = occ.addBox(0, 0, 0, W, H, T)
    cyl = occ.addCylinder(0, 0, -1, 0, 0, T + 2, R)
    occ.cut([(3, plate)], [(3, cyl)])
    occ.synchronize()
    return {
        "boundaries": {
            "hole": [s for s in _bbox_entities(2, 0, 0, 0, R, R, T)
                     if _bbox(2, s)[2] < EPS and _bbox(2, s)[5] > T - EPS],
            "left": _bbox_entities(2, 0, R, 0, 0, H, T),
            "bottom": _bbox_entities(2, R, 0, 0, W, 0, T),
            "right": _bbox_entities(2, W, 0, 0, W, H, T),
            "top": _bbox_entities(2, 0, H, 0, W, H, T),
            "front": _bbox_entities(2, 0, 0, 0, W, H, 0),
            "back": _bbox_entities(2, 0, 0, T, W, H, T),
        },
        "regions": {"domain": [t for _, t in gmsh.model.getEntities(3)]},
    }


@builder("cad_file")
def cad_file(spec):
    """Import STEP / IGES / BREP.  Named groups come from spec['groups'] (bounding boxes or
    points). For a 2D model, ``split`` (segments [x0, y0, x1, y1]) cuts edges as for
    ``rectangle``, e.g. to load a patch of an edge of an exported design.

    Meshing an imported file runs in a separate process with a time limit of
    ``mesh_timeout`` seconds (default 600; 0 meshes in this process without a limit), so a
    stall in Gmsh on a difficult surface ends with an error instead of hanging."""
    gmsh.model.occ.importShapes(spec["path"])
    gmsh.model.occ.synchronize()
    dim = 3 if gmsh.model.getEntities(3) else 2
    if spec.get("split"):
        if dim == 3:
            raise ValueError("'split' cuts edges of 2D models; for a 3D model, split the face in the CAD program")
        _split_2d(spec["split"])
    return {"boundaries": {}, "regions": {"domain": [t for _, t in gmsh.model.getEntities(dim)]}}


@builder("stl_file")
def stl_file(spec):
    """Closed triangulated surface (STL, e.g. an exported design) as a 3D domain; the volume
    mesh keeps the surface triangles. The surface is one boundary entity: select supports and
    loads by node coordinates (Mesh.nodes_where). With ``angle`` (degrees) it is split into
    patches at sharper edges, which bounding-box groups can select (slow for large surfaces)."""
    import os
    import tempfile

    from .export import _components, mesh_volume, read_stl
    V, F = read_stl(spec["path"])
    lab = _components(F, len(V))[F[:, 0]]
    comps = [F[lab == c] for c in np.unique(lab)]
    # one STL solid per connected surface: outer boundaries have a positive enclosed volume,
    # internal cavities (outward-oriented solid) a negative one
    vols = [mesh_volume(V, f) for f in comps]
    if all(v < 0 for v in vols):          # inward-oriented file
        vols = [-v for v in vols]
    fd, tmp = tempfile.mkstemp(suffix=".stl")
    with os.fdopen(fd, "w") as fh:
        for k, f in enumerate(comps):
            fh.write(f"solid c{k}\n")
            for a, b, c in f:
                fh.write("facet normal 0 0 0\nouter loop\n")
                for p in (V[a], V[b], V[c]):
                    fh.write(f"vertex {p[0]:.12g} {p[1]:.12g} {p[2]:.12g}\n")
                fh.write("endloop\nendfacet\n")
            fh.write(f"endsolid c{k}\n")
    try:
        gmsh.merge(tmp)
    finally:
        os.remove(tmp)
    gmsh.model.mesh.removeDuplicateNodes()
    surfs = [t for _, t in gmsh.model.getEntities(2)]
    if len(surfs) != len(comps):
        raise ValueError("could not read the STL surface components")
    if "angle" in spec:
        gmsh.model.mesh.classifySurfaces(math.radians(spec["angle"]), True, False, math.pi)
        gmsh.model.mesh.createGeometry()
        loops = [gmsh.model.geo.addSurfaceLoop([t for _, t in gmsh.model.getEntities(2)])]
        vols_out = [gmsh.model.geo.addVolume(loops)]
    else:
        lo = [V[np.unique(f)].min(0) for f in comps]
        hi = [V[np.unique(f)].max(0) for f in comps]
        outer = [k for k, v in enumerate(vols) if v > 0]
        holes = {k: [] for k in outer}
        for k, v in enumerate(vols):
            if v <= 0:   # cavity: the smallest outer surface whose bounding box contains it
                cand = [o for o in outer if np.all(lo[o] <= lo[k] + 1e-9) and np.all(hi[o] >= hi[k] - 1e-9)]
                if cand:
                    holes[min(cand, key=lambda o: vols[o])].append(k)
        vols_out = []
        for o in outer:
            loops = [gmsh.model.geo.addSurfaceLoop([surfs[o]])] + \
                    [gmsh.model.geo.addSurfaceLoop([surfs[h]]) for h in holes[o]]
            vols_out.append(gmsh.model.geo.addVolume(loops))
    gmsh.model.geo.synchronize()
    return {"boundaries": {}, "regions": {"domain": vols_out}}


_COMMON_KEYS = {"type", "groups", "node_sets"}
_MESH_KEYS = {"cad_file": {"mesh_timeout"}}   # read by mesh.generate, not by the builder


def used_keys(gtype: str) -> set | None:
    """The spec keys a geometry type reads (from the source of its builder and the helpers it
    calls), or None for a type that is not built here."""
    import inspect
    import re
    fn = BUILDERS.get(gtype)
    if fn is None:
        return None
    src = inspect.getsource(fn)
    helpers = {n for n in re.findall(r"\b(_[a-z0-9_]+)\(", src) if callable(globals().get(n))}
    src += "".join(inspect.getsource(globals()[n]) for n in helpers)
    return _COMMON_KEYS | _MESH_KEYS.get(gtype, set()) | set(re.findall(r'spec(?:\.get\(|\[)"([A-Za-z_0-9]+)"', src))


def unused_keys(spec: dict) -> list:
    """Keys of a geometry spec that its type does not use (likely a mistake)."""
    keys = used_keys(spec.get("type", ""))
    return [] if keys is None else sorted(k for k in spec if k not in keys)


def build(spec) -> dict:
    """Build geometry in the active Gmsh session; apply optional bbox group selectors."""
    if spec["type"] not in BUILDERS:
        raise ValueError(f"unknown geometry type {spec['type']!r}; available: {sorted(BUILDERS)}")
    groups = BUILDERS[spec["type"]](spec)
    dim = model_dim()
    for name, sel in spec.get("groups", {}).items():
        ents = []
        if "bbox" in sel:
            ents += _bbox_entities(dim - 1, *sel["bbox"], tol=sel.get("tol", 1e-6))
        if "points" in sel:
            ents += _point_entities(dim - 1, sel["points"], sel.get("tol"))
        if "bbox" not in sel and "points" not in sel:
            raise ValueError(f"group {name!r} needs 'bbox' or 'points'")
        if not ents:
            what = "curve" if dim == 2 else "face"
            raise ValueError(f"group {name!r} matched no boundary {what}: a bbox selects only whole "
                             f"{what}s lying inside it" + (" (use 'split' to cut a patch of an edge)"
                                                          if dim == 2 else ""))
        groups["boundaries"][name] = sorted(set(ents))
    return groups


def _point_entities(dim, points, tol=None):
    """For each point, the boundary entity (face in 3D, edge in 2D) closest to it. A point
    farther than ``tol`` (default 1e-4 x the model size) from every entity is an error: the
    selection no longer matches the geometry."""
    ents = [t for _, t in gmsh.model.getEntities(dim)]
    lo = gmsh.model.getBoundingBox(-1, -1)
    size = math.dist(lo[:3], lo[3:]) or 1.0
    tol = tol if tol is not None else 1e-4 * size
    boxes = {t: gmsh.model.getBoundingBox(dim, t) for t in ents}
    out = []
    for p in points:
        p = [float(v) for v in p] + [0.0] * (3 - len(p))
        cand = []
        for t in ents:
            b = boxes[t]
            if math.dist(p, [min(max(p[i], b[i]), b[i + 3]) for i in range(3)]) > tol:
                continue
            d = math.dist(p, gmsh.model.getClosestPoint(dim, t, p)[0])
            if d <= tol:
                cand.append((d, t))
        if not cand:
            raise ValueError(f"no boundary entity within {tol:.3g} of the point {p}")
        if len(cand) > 1:     # the closest point is on the untrimmed surface: prefer the trimmed face
            inside = [c for c in cand if gmsh.model.isInside(dim, c[1], p)]
            cand = inside or cand
        out.append(min(cand)[1])
    return out


def model_dim() -> int:
    return 3 if gmsh.model.getEntities(3) else 2


def export_step(spec, path: str):
    """Build the geometry and write it as a STEP (or BREP by extension) file."""
    from .mesh import gmsh_session
    with gmsh_session():
        build(spec)
        gmsh.write(path)
    return path
