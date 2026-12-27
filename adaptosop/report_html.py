# Copyright (c) 2026 D. Nguyen Kien. Part of AdaptOSOP, released under the MIT License (see LICENSE).
"""Self-contained ``results.html``: the results of a run in an interactive 3D view that opens in
any web browser, with nothing to install and no internet connection.

The page holds the mesh (corner nodes and elements), the scalar fields of ``results.vtu`` and a
small WebGL viewer written for AdaptOSOP (no third-party JavaScript). The viewer extracts, in
the browser, the boundary of the elements that pass the density threshold and lie on one side
of the section plane, so the threshold slider and the section plane work on the full model.
Above ``max_bytes`` of mesh data the page holds only the surface of the solid region
(density >= 0.5) and says so; the threshold and section tools are then switched off.
"""
from __future__ import annotations

import base64
import datetime
import html
import json
import os

import numpy as np

from .model import Mesh

MAX_BYTES = 40e6          # mesh + field data embedded in full mode
CELL_KIND = {"tri3": "tri", "tri6": "tri", "quad4": "quad", "quad8": "quad", "quad9": "quad",
             "tet4": "tet", "tet10": "tet", "hex8": "hex", "hex20": "hex"}
HEX_FACES = ((0, 3, 2, 1), (4, 5, 6, 7), (0, 1, 5, 4), (1, 2, 6, 5), (2, 3, 7, 6), (3, 0, 4, 7))
LABELS = {"von_mises_solid": "von Mises stress (solid material)", "von_mises": "von Mises stress",
          "von_mises_solid_nodal": "von Mises stress (solid material)", "von_mises_nodal": "von Mises stress",
          "density": "density", "density_nodal": "density",
          "displacement": "displacement magnitude", "temperature": "temperature",
          "mode_1": "mode 1 (magnitude)", "design_variable": "design variable"}
COLOURS = [[0.0, 0.0, 1.0], [0.0, 1.0, 1.0], [0.0, 1.0, 0.0], [1.0, 1.0, 0.0], [1.0, 0.0, 0.0]]
PREFERRED = ("von_mises_solid", "von_mises", "displacement", "density", "temperature")


def _b64(a, dtype) -> str:
    return base64.b64encode(np.ascontiguousarray(a, dtype=dtype).tobytes()).decode("ascii")


def _nodal(mesh: Mesh, v) -> np.ndarray:
    """Volume-weighted average of a cell field at the nodes."""
    el, w = mesh.corner_elements, mesh.measures()
    num, den = np.zeros(mesh.n_nodes), np.zeros(mesh.n_nodes)
    np.add.at(num, el, (np.asarray(v, float) * w)[:, None])
    np.add.at(den, el, w[:, None])
    return num / np.where(den > 0, den, 1.0)


def _linear(mesh: Mesh):
    """Linear simplices of the corner mesh: (corner nodes used, points, simplices, A) where the
    points are those nodes followed by element (and, for hexahedra, face) centres, and A (sparse)
    maps nodal values to the points. Quadrilaterals become 4 triangles, hexahedra 24 tetrahedra
    around face and body centres, so neighbouring elements share their faces exactly."""
    from scipy import sparse
    el = mesh.corner_elements
    used = np.unique(el)
    remap = np.full(mesh.n_nodes, -1)
    remap[used] = np.arange(len(used))
    E, n = remap[el], len(used)
    kind = CELL_KIND[mesh.etype]
    rows, cols, vals = [np.arange(n)], [np.arange(n)], [np.ones(n)]
    if kind in ("tri", "tet"):
        simp = E
    elif kind == "quad":
        c = n + np.arange(len(E))
        rows.append(np.repeat(c, 4)), cols.append(E.ravel()), vals.append(np.full(E.size, 0.25))
        simp = np.concatenate([np.column_stack([E[:, i], E[:, (i + 1) % 4], c]) for i in range(4)])
    else:
        faces = np.concatenate([E[:, list(f)] for f in HEX_FACES])
        uniq, finv = np.unique(np.sort(faces, axis=1), axis=0, return_inverse=True)
        finv = finv.ravel()
        fc = n + np.arange(len(uniq))
        rows.append(np.repeat(fc, 4)), cols.append(uniq.ravel()), vals.append(np.full(uniq.size, 0.25))
        bc = n + len(uniq) + np.arange(len(E))
        rows.append(np.repeat(bc, 8)), cols.append(E.ravel()), vals.append(np.full(E.size, 0.125))
        ne, tets = len(E), []
        for k, f in enumerate(HEX_FACES):
            fk = fc[finv[k * ne:(k + 1) * ne]]
            for i in range(4):
                tets.append(np.column_stack([E[:, f[i]], E[:, f[(i + 1) % 4]], fk, bc]))
        simp = np.concatenate(tets)
    r, c_, v = np.concatenate(rows), np.concatenate(cols), np.concatenate(vals)
    A = sparse.csr_matrix((v, (r, c_)), shape=(int(r.max()) + 1, n))
    return used, simp, A


def _fields(mesh: Mesh, cell_data: dict, point_data: dict):
    """[(name, label, nodal values)] of the scalar fields, preferred first (cell fields averaged
    to the nodes, unless the nodal version is in the point data), the nodal density (or None)
    and the displacement (n, 3) (or None)."""
    cell_data, point_data = cell_data or {}, point_data or {}
    nn, out, disp = mesh.n_nodes, {}, None
    for name, v in point_data.items():
        v = np.asarray(v, float)
        if v.ndim == 1 and len(v) == nn:
            out[name.removesuffix("_nodal")] = v
        elif v.ndim == 2 and len(v) == nn:
            out[name] = np.linalg.norm(v, axis=1)
            if name == "displacement":
                disp = np.zeros((nn, 3))
                disp[:, :v.shape[1]] = v
    for name, v in cell_data.items():
        v = np.asarray(v, float)
        if v.ndim == 1 and len(v) == mesh.n_elements and name not in out:
            out[name] = _nodal(mesh, v)
    rho = out.get("density")
    rank = {n: i for i, n in enumerate(PREFERRED)}
    names = sorted(out, key=lambda n: rank.get(n, len(PREFERRED)))
    return [(n, LABELS.get(n, n.replace("_", " ")), out[n]) for n in names], rho, disp


def _boundary(simp: np.ndarray, P: np.ndarray) -> np.ndarray:
    """Faces of tetrahedra that belong to one tetrahedron only, ordered with outward normals."""
    from .export import TET_FACES
    fl = np.concatenate([simp[:, list(f[:3])] for f in TET_FACES])
    opp = np.concatenate([simp[:, f[3]] for f in TET_FACES])
    _, inv, cnt = np.unique(np.sort(fl, axis=1), axis=0, return_inverse=True, return_counts=True)
    one = cnt[inv.ravel()] == 1
    fl, opp = fl[one], opp[one]
    a, b, c = P[fl[:, 0]], P[fl[:, 1]], P[fl[:, 2]]
    inward = np.einsum("ij,ij->i", np.cross(b - a, c - a), P[opp] - a) > 0
    fl[inward] = fl[inward][:, [0, 2, 1]]
    return fl


def _iso_surface(mesh: Mesh, cell_data: dict):
    """Large 3D models: the smooth closed surface of the design (as exported to STL), or the
    boundary of the mesh without a density. Returns (points, triangles, nearest corner node)."""
    from scipy.spatial import cKDTree
    used = np.unique(mesh.corner_elements)
    if cell_data and "density" in cell_data:
        from .export import ExportOptions, design_surface
        V, F, _ = design_surface(mesh, np.asarray(cell_data["density"], float), ExportOptions(iso=0.5))
    else:
        _, simp, A = _linear(mesh)
        P = A @ mesh.nodes[used]
        F = _boundary(simp, P)
        keep = np.unique(F)
        remap = np.full(len(P), -1)
        remap[keep] = np.arange(len(keep))
        V, F = P[keep], remap[F]
    near = used[cKDTree(mesh.nodes[used]).query(V)[1]]
    return np.asarray(V, float), np.asarray(F, int), near


def results_payload(mesh: Mesh, cell_data: dict | None = None, point_data: dict | None = None,
                    summary: dict | None = None, max_bytes: float = MAX_BYTES,
                    units: dict | None = None) -> dict:
    """The data of the page (JSON-serialisable; arrays base64-encoded).

    Full mode: the linear simplices of the mesh (and, in 3D, their outer faces) with nodal
    fields; the page draws the boundary of the region where the nodal density is above the
    threshold (an iso-surface inside the part) and colours it by interpolated nodal values.
    Surface mode (3D above ``max_bytes``): only the smooth design surface, with the values of
    the nearest node. ``units``: physical quantity -> unit (see :func:`units_of`)."""
    if CELL_KIND.get(mesh.etype) is None:
        raise ValueError(f"results.html does not support element type {mesh.etype}")
    fields, rho, disp = _fields(mesh, cell_data or {}, point_data or {})
    used, simp, A = _linear(mesh)
    npts = A.shape[0]
    nbytes = npts * 4 * (3 + len(fields) + (3 if disp is not None else 0) + 1) + simp.size * 4 * 2
    mode, bfaces = "full", None
    if nbytes > max_bytes and mesh.dim == 3:
        mode = "surface"
        X, simp, near = _iso_surface(mesh, cell_data)
        def pick(f):
            return f[near]
    else:
        X = np.zeros((npts, 3))
        X[:, :mesh.dim] = A @ mesh.nodes[used]
        def pick(f):
            return A @ f[used]
        if mesh.dim == 3:
            bfaces = _boundary(simp, X)
    D = None if disp is None else (disp[near] if mode == "surface" else A @ disp[used])
    R = None if rho is None else pick(rho)
    solid = R >= 0.5 if R is not None and (R >= 0.5).any() else np.ones(len(X), bool)
    out = []
    for n, lab, v in fields:
        v = pick(v)
        u = field_unit(n, units)
        out.append({"name": n, "label": lab, "unit": u, "data": _b64(v, np.float32),
                    "min": float(np.min(v[solid])), "max": float(np.max(v[solid])),
                    "p99": float(np.percentile(v[solid], 99))})
    return {"version": 2, "dim": int(mesh.dim), "mode": mode,
            "n_points": int(len(X)), "n_simplices": int(len(simp)), "nodes": _b64(X, np.float32),
            "simplices": _b64(simp, np.int32), "nsv": int(simp.shape[1]),
            "bfaces": None if bfaces is None else _b64(bfaces, np.int32),
            "n_bfaces": 0 if bfaces is None else int(len(bfaces)),
            "colours": COLOURS, "fields": out,
            "density": None if R is None else _b64(R, np.float32),
            "displacement": None if D is None else _b64(D, np.float32),
            "length_unit": (units or {}).get("length", ""),
            "summary": summary or {}}


# ---- units -----------------------------------------------------------------------------------
UNIT_SYSTEMS = {
    "N-mm-MPa": {"length": "mm", "force": "N", "stress": "MPa", "energy": "N\u00b7mm", "frequency": "Hz"},
    "N-m-Pa": {"length": "m", "force": "N", "stress": "Pa", "energy": "J", "frequency": "Hz"},
    "none": {},
}
FIELD_QUANTITY = {"von_mises": "stress", "von_mises_solid": "stress", "displacement": "length",
                  "temperature": "temperature", "mode_1": "length"}
SUMMARY_QUANTITY = {"compliance": "energy", "max von Mises (solid)": "stress",
                    "99th percentile von Mises": "stress", "max von Mises": "stress",
                    "max displacement": "length", "fundamental frequency": "frequency",
                    "max temperature": "temperature"}


def units_of(project: dict | None) -> dict:
    """Physical quantity -> unit of a project: ``"units"`` is ``"N-mm-MPa"`` (the default, as in
    FreeCAD and the STEP export), ``"N-m-Pa"``, ``"none"`` or a dict such as
    ``{"length": "mm", "stress": "MPa", "temperature": "\u00b0C"}`` (missing quantities have no
    unit). AdaptOSOP itself has no units; this only labels the results."""
    u = (project or {}).get("units", "N-mm-MPa")
    if isinstance(u, dict):
        return {str(k): str(v) for k, v in u.items()}
    if u not in UNIT_SYSTEMS:
        raise ValueError(f"units must be one of {sorted(UNIT_SYSTEMS)} or a dict, not {u!r}")
    return dict(UNIT_SYSTEMS[u])


def field_unit(name: str, units: dict | None) -> str:
    q = FIELD_QUANTITY.get(name.removesuffix("_nodal"))
    return (units or {}).get(q, "") if q else ""


def label(name: str, units: dict | None = None) -> str:
    """Label of a field with its unit, e.g. ``von Mises stress (solid material) [MPa]``."""
    base = name[:-6] if name.endswith("_nodal") and name not in LABELS else name
    lab = LABELS.get(base, base.replace("_", " "))
    u = field_unit(name, units)
    return f"{lab} [{u}]" if u else lab


def colour_map(n: int = 256):
    """The colour map of all AdaptOSOP result views: FreeCAD's blue-cyan-green-yellow-red, so
    results.html, the PyVista viewer and FreeCAD look the same (a matplotlib colormap)."""
    from matplotlib.colors import LinearSegmentedColormap
    return LinearSegmentedColormap.from_list("adaptosop", COLOURS, N=n)


def write_results_html(path: str, mesh: Mesh, cell_data: dict | None = None, point_data: dict | None = None,
                       summary: dict | None = None, title: str = "AdaptOSOP results",
                       max_bytes: float = MAX_BYTES, units: dict | None = None,
                       smoothed_png: str | None = None, check_png: str | None = None) -> str:
    """Write the self-contained viewer page and return its path. ``smoothed_png``: the picture
    of the strongly smoothed design (design_smoothed.png), shown as a second view;
    ``check_png``: its stress check (smoothed_check.png), a third view."""
    data = results_payload(mesh, cell_data, point_data, summary, max_bytes, units)
    data["smoothed_png"] = _data_uri(smoothed_png) if smoothed_png else None
    data["check_png"] = _data_uri(check_png) if check_png else None
    page = _TEMPLATE.replace("__FAVICON__", _favicon()).replace("__TITLE__", html.escape(title)).replace(
        "__DATA__", json.dumps(data).replace("</", "<\\/")).replace("__SCRIPT__", _SCRIPT)
    with open(path, "w", encoding="utf-8") as f:
        f.write(page)
    return path


def summary_of(results_json: dict, units: dict | None = None) -> dict:
    """The summary panel of the page from a results.json document (labels with units)."""
    from . import __version__
    r = results_json.get("results", {})
    s = {"project": results_json.get("name", ""), "AdaptOSOP": __version__,
         "date": datetime.date.today().isoformat()}
    for key, label in (("compliance", "compliance"), ("volume_fraction", "volume fraction"),
                       ("max_von_mises_solid", "max von Mises (solid)"),
                       ("von_mises_solid_p99", "99th percentile von Mises"),
                       ("max_von_mises", "max von Mises"), ("max_displacement", "max displacement"),
                       ("frequency", "fundamental frequency"), ("max_temperature", "max temperature")):
        v = r.get(key)
        if isinstance(v, (int, float)):
            s[_with_unit(label, units)] = float(v)
    fm = results_json.get("final_mesh") or results_json.get("mesh") or {}
    if isinstance(fm, dict) and fm.get("n_elements"):
        s["elements"] = int(fm["n_elements"])
    return s


def _with_unit(label: str, units: dict | None) -> str:
    u = (units or {}).get(SUMMARY_QUANTITY.get(label, ""), "")
    return f"{label} [{u}]" if u else label


def result_units(outdir: str) -> dict:
    """The units of a result folder, from its project.json (default N-mm-MPa)."""
    p = os.path.join(outdir, "project.json")
    try:
        with open(p) as f:
            return units_of(json.load(f))
    except (OSError, ValueError):
        return units_of(None)


def write_report(outdir: str, title: str | None = None, max_bytes: float = MAX_BYTES) -> str | None:
    """results.html from results.vtu and results.json in a result folder (None if there is no
    results.vtu)."""
    from .io import read_vtu
    vtu = os.path.join(outdir, "results.vtu")
    if not os.path.exists(vtu):
        return None
    mesh, pdata, cdata = read_vtu(vtu)
    rj = {}
    jp = os.path.join(outdir, "results.json")
    if os.path.exists(jp):
        with open(jp) as f:
            rj = json.load(f)
    units = result_units(outdir)
    summ = summary_of(rj, units)
    disp = pdata.get("displacement")
    if disp is not None:
        summ[_with_unit("max displacement", units)] = float(np.max(np.linalg.norm(np.asarray(disp, float), axis=1)))
    name = title or (f"AdaptOSOP – {rj['name']}" if rj.get("name") else "AdaptOSOP results")
    png = os.path.join(outdir, "design_smoothed.png")
    chk = os.path.join(outdir, "smoothed_check.png")
    return write_results_html(os.path.join(outdir, "results.html"), mesh, cdata, pdata, summ, name,
                              max_bytes, units, png if os.path.exists(png) else None,
                              chk if os.path.exists(chk) else None)


def _data_uri(path: str) -> str | None:
    """A PNG file as a data URI (the page stays self-contained); None if it cannot be read."""
    import base64
    try:
        with open(path, "rb") as f:
            return "data:image/png;base64," + base64.b64encode(f.read()).decode()
    except OSError:
        return None


def _favicon() -> str:
    """The AdaptOSOP icon as a data URI."""
    return _data_uri(os.path.join(os.path.dirname(__file__), "assets", "adaptosop-icon-64.png")) or "data:,"


_TEMPLATE = """<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>__TITLE__</title>
<link rel="icon" type="image/png" href="__FAVICON__">
<!-- Written by AdaptOSOP (MIT License, Copyright (c) 2026 D. Nguyen Kien). The viewer below is
     part of AdaptOSOP; it uses no third-party code. The colour map is FreeCAD's
     blue-cyan-green-yellow-red, as in the other AdaptOSOP result views. -->
<style>
 html,body{margin:0;height:100%;font:13px/1.4 system-ui,-apple-system,Segoe UI,Roboto,sans-serif;color:#1d2433;background:#f4f5f7}
 #app{display:flex;height:100%}
 #side{width:290px;flex:none;overflow:auto;padding:14px 16px;background:#fff;border-right:1px solid #dde1e7;box-sizing:border-box}
 #view{flex:1;position:relative;min-width:0}
 canvas#gl{width:100%;height:100%;display:block;cursor:grab}
 h1{font-size:15px;margin:0 0 2px} .sub{color:#5b6475;font-size:12px;margin-bottom:12px}
 fieldset{border:0;border-top:1px solid #e6e9ee;margin:10px 0 0;padding:10px 0 0}
 legend{font-weight:600;padding:0;font-size:12px;text-transform:uppercase;letter-spacing:.04em;color:#5b6475}
 label{display:block;margin:6px 0 2px} select,input[type=number]{width:100%;box-sizing:border-box;padding:3px 4px}
 input[type=range]{width:100%} .row{display:flex;gap:6px} .row>*{flex:1}
 table{border-collapse:collapse;width:100%} td{padding:2px 0;vertical-align:top} td.v{text-align:right;font-variant-numeric:tabular-nums}
 #note{display:none;background:#fff6db;border:1px solid #f0d78c;padding:6px 8px;margin-top:8px;border-radius:4px}
 #bar{position:absolute;right:16px;top:16px;background:rgba(255,255,255,.92);padding:8px 10px;border-radius:6px;box-shadow:0 1px 3px rgba(0,0,0,.15)}
 #bar .t{font-weight:600;margin-bottom:4px;max-width:260px}
 #tip{position:absolute;pointer-events:none;background:rgba(29,36,51,.9);color:#fff;padding:3px 7px;border-radius:4px;display:none;font-variant-numeric:tabular-nums}
 #help{position:absolute;left:12px;bottom:10px;color:#5b6475;font-size:12px}
 button{padding:4px 8px;margin-top:6px} button.on{background:#1d2433;color:#fff;border-color:#1d2433}
 #smv{display:none;position:absolute;inset:0;z-index:3;background:#fff;overflow:auto;padding:16px;box-sizing:border-box}
 #smv img{display:block;max-width:100%;max-height:100%;margin:auto}
</style></head><body>
<div id="app"><div id="side">
 <h1>__TITLE__</h1><div class="sub">Interactive results &middot; AdaptOSOP</div>
 <fieldset id="fs_dv" style="display:none"><legend>Design view</legend>
  <div class="row"><button id="dv_int">interactive</button><button id="dv_sm">strongly smoothed</button></div>
  <button id="dv_ck" style="display:none">stress check of the smoothed design</button>
 </fieldset>
 <fieldset><legend>Field</legend>
  <select id="field"></select>
  <div class="row"><div><label for="cmin">min</label><input id="cmin" type="number" step="any"></div>
  <div><label for="cmax">max</label><input id="cmax" type="number" step="any"></div></div>
  <button id="crange">full range</button> <button id="c99">up to 99th percentile</button>
 </fieldset>
 <fieldset id="fs_thr"><legend>Density threshold</legend>
  <input id="thr" type="range" min="0" max="1" step="0.01" value="0.5"><span id="thr_v">0.50</span>
 </fieldset>
 <fieldset id="fs_sec"><legend>Section</legend>
  <select id="sec_axis"><option value="">none</option><option value="0">x</option><option value="1">y</option><option value="2">z</option></select>
  <input id="sec_pos" type="range" min="0" max="1" step="0.005" value="0.5">
  <label><input id="sec_flip" type="checkbox"> keep the other side</label>
 </fieldset>
 <fieldset id="fs_def"><legend>Deformed shape</legend>
  <label for="def">scale factor</label><input id="def" type="range" min="0" max="2" step="0.01" value="0"><span id="def_v">0</span>
 </fieldset>
 <fieldset><legend>View</legend>
  <div class="row"><button data-v="iso">iso</button><button data-v="x">x</button><button data-v="y">y</button><button data-v="z">z</button></div>
  <label><input id="edges" type="checkbox"> triangle edges</label>
  <button id="png">save picture (PNG)</button>
 </fieldset>
 <fieldset><legend>Summary</legend><table id="sum"></table></fieldset>
 <div id="note"></div>
</div>
<div id="view"><canvas id="gl"></canvas><div id="bar"><div class="t" id="bar_t"></div><canvas id="cbar" width="260" height="36"></canvas></div>
<div id="smv"><img id="smimg" alt="After AdaptOSOP run and strongly smoothed design"></div>
<div id="tip"></div><div id="help">drag: rotate &middot; right-drag or shift-drag: pan &middot; wheel: zoom &middot; hover: value</div></div></div>
<script id="data" type="application/json">__DATA__</script>
<script>__SCRIPT__</script>
<script>(function(){ const D=JSON.parse(document.getElementById('data').textContent); if(!D.smoothed_png) return;
 const fs=document.getElementById('fs_dv'), v=document.getElementById('smv'), img=document.getElementById('smimg'),
 a=document.getElementById('dv_int'), b=document.getElementById('dv_sm'), c=document.getElementById('dv_ck');
 fs.style.display=''; if(D.check_png) c.style.display='';
 function show(k){ v.style.display=k?'block':'none'; if(k) img.src=(k==='ck'?D.check_png:D.smoothed_png);
  a.classList.toggle('on',!k); b.classList.toggle('on',k==='sm'); c.classList.toggle('on',k==='ck'); }
 a.onclick=()=>show(''); b.onclick=()=>show('sm'); c.onclick=()=>show('ck'); show(''); })();</script>
</body></html>
"""

_SCRIPT = r"""
"use strict";
const D = JSON.parse(document.getElementById('data').textContent);
function dec(b64, T){ if(!b64) return null; const s=atob(b64); const u=new Uint8Array(s.length); for(let i=0;i<s.length;i++) u[i]=s.charCodeAt(i); return new T(u.buffer); }
const X = dec(D.nodes, Float32Array), S = dec(D.simplices, Int32Array), nsv = D.nsv, NP = D.n_points, NS = D.n_simplices;
const BF = dec(D.bfaces, Int32Array), RHO = dec(D.density, Float32Array), DISP = dec(D.displacement, Float32Array);
const F = D.fields.map(f => ({...f, v: dec(f.data, Float32Array)}));
const CM = D.colours, full = D.mode==='full', dim3 = D.dim===3;
function cmap(t){ t=Math.min(1,Math.max(0,t))*(CM.length-1); const i=Math.min(CM.length-2,Math.floor(t)), f=t-i, a=CM[i], b=CM[i+1];
  return [a[0]+(b[0]-a[0])*f, a[1]+(b[1]-a[1])*f, a[2]+(b[2]-a[2])*f]; }
const lo=[1e300,1e300,1e300], hi=[-1e300,-1e300,-1e300];
for(let i=0;i<NP;i++) for(let k=0;k<3;k++){ const v=X[3*i+k]; if(v<lo[k]) lo[k]=v; if(v>hi[k]) hi[k]=v; }
const ctr=[0,1,2].map(k=>(lo[k]+hi[k])/2), diag=Math.hypot(hi[0]-lo[0],hi[1]-lo[1],hi[2]-lo[2])||1;
const hel = diag/Math.pow(Math.max(NS,1)/(dim3?5:2), dim3?1/3:1/2);       // typical element size
let umax=0; if(DISP) for(let i=0;i<NP;i++) umax=Math.max(umax,Math.hypot(DISP[3*i],DISP[3*i+1],DISP[3*i+2]));
const autoScale = umax>0 ? 0.1*diag/umax : 0;
const st = {field:0, cmin:0, cmax:1, thr:0.5, axis:'', pos:0.5, flip:false, def:0, edges:false};
// ---- UI
const $=id=>document.getElementById(id);
const title=f=>f.label+(f.unit?' ['+f.unit+']':'');
F.forEach((f,i)=>{ const o=document.createElement('option'); o.value=i; o.textContent=title(f); $('field').appendChild(o); });
if(!F.length){ const o=document.createElement('option'); o.textContent='(no field)'; $('field').appendChild(o); }
if(!RHO || !full) $('fs_thr').style.display='none';
if(!full) $('fs_sec').style.display='none';
if(!DISP) $('fs_def').style.display='none';
if(!full){ $('note').style.display='block'; $('note').textContent='Large model: this page holds only the smooth surface of the design (density \u2265 0.5), with the values of the nearest node; the threshold and section tools are off. Use "adaptosop view" for the full model.'; }
const fmt=v=>{ if(v===0) return '0'; const a=Math.abs(v); return (a>=1e5||a<1e-3)? v.toExponential(3) : (+v.toPrecision(4)).toString(); };
const sum=D.summary||{}; for(const k in sum){ const tr=document.createElement('tr'); const v=sum[k];
  tr.innerHTML='<td></td><td class="v"></td>'; tr.children[0].textContent=k; tr.children[1].textContent=typeof v==='number'?fmt(v):String(v); $('sum').appendChild(tr); }
// colour range over the shown region (nodes inside it and the vertices of its surface), as a
// clip filter in FreeCAD or PyVista gives it
let INSIDE=null;
function setRange(p99){ const f=F[st.field]; if(!f) return; let a=[];
  if(INSIDE) for(let i=0;i<NP;i++) if(INSIDE[i]) a.push(f.v[i]);
  for(let v=0;v<NV;v++) a.push(at(f.v,v));
  if(!a.length){ st.cmin=f.min; st.cmax=p99?f.p99:f.max; }
  else { a.sort((x,y)=>x-y); st.cmin=a[0]; st.cmax=p99? a[Math.min(a.length-1,Math.floor(0.99*(a.length-1)))] : a[a.length-1]; }
  if(!(st.cmax>st.cmin)) st.cmax=st.cmin+1;
  $('cmin').value=fmt(st.cmin); $('cmax').value=fmt(st.cmax); }
$('field').onchange=e=>{ st.field=+e.target.value; setRange(false); recolor(); };
$('cmin').onchange=e=>{ st.cmin=+e.target.value; recolor(); }; $('cmax').onchange=e=>{ st.cmax=+e.target.value; recolor(); };
$('crange').onclick=()=>{ setRange(false); recolor(); }; $('c99').onclick=()=>{ setRange(true); recolor(); };
$('thr').oninput=e=>{ st.thr=+e.target.value; $('thr_v').textContent=st.thr.toFixed(2); rebuild(); };
$('sec_axis').onchange=e=>{ st.axis=e.target.value; rebuild(); }; $('sec_pos').oninput=e=>{ st.pos=+e.target.value; rebuild(); };
$('sec_flip').onchange=e=>{ st.flip=e.target.checked; rebuild(); };
$('def').oninput=e=>{ st.def=+e.target.value; $('def_v').textContent=(st.def*autoScale).toPrecision(3); place(); draw(); };
$('edges').onchange=e=>{ st.edges=e.target.checked; draw(); };
// ---- surface of {nodal density >= threshold} cut by the section plane: the iso-surface of the
// density clipped by the plane, the section face clipped by the iso-surface, and the outer faces
// of the mesh clipped by both. A vertex is a weighted sum of up to 4 nodes (VN, VW), so values
// are interpolated, and is shared by the elements around it (vertices are keyed by their nodes).
let NV=0, VN, VW, VX, TRI, GRP, nt=0, BASE;
function surface(){
  const vn=[], vw=[], vx=[], v1=[], v2=[], tri=[], grp=[], vmap=new Map();
  const addv=(key,ns,ws,s1,s2)=>{ let i=vmap.get(key); if(i!==undefined) return i; i=v1.length; vmap.set(key,i);
    let x=0,y=0,z=0; for(let j=0;j<4;j++){ const n=j<ns.length?ns[j]:ns[0], w=j<ns.length?ws[j]:0; vn.push(n); vw.push(w); x+=w*X[3*n]; y+=w*X[3*n+1]; z+=w*X[3*n+2]; }
    vx.push(x,y,z); v1.push(s1); v2.push(s2); return i; };
  if(!full){ for(let i=0;i<NP;i++) addv(i,[i],[1],1,1);
    for(let t=0;t<NS;t++){ tri.push(S[3*t],S[3*t+1],S[3*t+2]); grp.push(0); }
    return {vn, vw, vx, tri, grp, inside:null}; }
  const ax=st.axis===''?-1:+st.axis, cut=ax>=0? lo[ax]+st.pos*(hi[ax]-lo[ax]) : 0;
  const g1=new Float32Array(NP), g2=new Float32Array(NP);
  const nudge=v=>Math.abs(v)<1e-6? 1e-6 : v;
  for(let i=0;i<NP;i++){ g1[i]=nudge(RHO? RHO[i]-st.thr : 1); g2[i]=nudge(ax>=0? (st.flip? X[3*i+ax]-cut : cut-X[3*i+ax])/hel : 1); }
  const node=a=>addv(4*a,[a],[1],g1[a],g2[a]);
  const edge=(a,b,k)=>{ if(a>b){ const c=a; a=b; b=c; } const g=k===1?g1:g2, t=g[a]/(g[a]-g[b]);
    return addv(4*(a*NP+b)+k,[a,b],[1-t,t],g1[a]+t*(g1[b]-g1[a]),g2[a]+t*(g2[b]-g2[a])); };
  const val=(v,k)=>k===1?v1[v]:v2[v];
  const mid=(p,q,k)=>{ const sp=vw[4*p]===1, sq=vw[4*q]===1;
    if(sp&&sq) return edge(vn[4*p],vn[4*q],k);
    if(p>q){ const c=p; p=q; q=c; } const t=val(p,k)/(val(p,k)-val(q,k)), m=new Map();
    for(let j=0;j<4;j++){ const wp=(1-t)*vw[4*p+j], wq=t*vw[4*q+j]; if(wp) m.set(vn[4*p+j],(m.get(vn[4*p+j])||0)+wp); if(wq) m.set(vn[4*q+j],(m.get(vn[4*q+j])||0)+wq); }
    return addv(-(1+(p*67108864+q)*4+k),[...m.keys()],[...m.values()],v1[p]+t*(v1[q]-v1[p]),v2[p]+t*(v2[q]-v2[p])); };
  const clip=(poly,k)=>{ const out=[]; for(let j=0;j<poly.length;j++){ const p=poly[j], q=poly[(j+1)%poly.length];
      const ip=val(p,k)>0, iq=val(q,k)>0; if(ip) out.push(p); if(ip!==iq) out.push(mid(p,q,k)); } return out; };
  const emit=(poly,gr)=>{ for(let j=1;j+1<poly.length;j++){ tri.push(poly[0],poly[j],poly[j+1]); grp.push(gr); } };
  const faces=dim3? BF : S, nf=dim3? D.n_bfaces : NS;
  for(let t=0;t<nf;t++){ const a=faces[3*t], b=faces[3*t+1], c=faces[3*t+2];
    if(g1[a]<0&&g1[b]<0&&g1[c]<0 || g2[a]<0&&g2[b]<0&&g2[c]<0) continue;
    emit(clip(clip([node(a),node(b),node(c)],1),2),2); }
  if(dim3){ const n=[0,0,0,0], ins=[], out=[];
    const iso=(k)=>{ const g=k===1?g1:g2; ins.length=0; out.length=0; for(let j=0;j<4;j++) (g[n[j]]>0?ins:out).push(n[j]);
      if(!ins.length||!out.length) return null; let p;
      if(ins.length===1) p=[edge(ins[0],out[0],k),edge(ins[0],out[1],k),edge(ins[0],out[2],k)];
      else if(ins.length===3) p=[edge(out[0],ins[0],k),edge(out[0],ins[1],k),edge(out[0],ins[2],k)];
      else p=[edge(ins[0],out[0],k),edge(ins[0],out[1],k),edge(ins[1],out[1],k),edge(ins[1],out[0],k)];
      const A=3*p[0], B=3*p[1], C=3*p[2];
      const u=[vx[B]-vx[A],vx[B+1]-vx[A+1],vx[B+2]-vx[A+2]], w=[vx[C]-vx[A],vx[C+1]-vx[A+1],vx[C+2]-vx[A+2]];
      const nn=[u[1]*w[2]-u[2]*w[1],u[2]*w[0]-u[0]*w[2],u[0]*w[1]-u[1]*w[0]], d=[0,0,0];
      for(const q of out) for(let j=0;j<3;j++) d[j]+=X[3*q+j]/out.length;
      for(const q of ins) for(let j=0;j<3;j++) d[j]-=X[3*q+j]/ins.length;
      if(nn[0]*d[0]+nn[1]*d[1]+nn[2]*d[2]<0) p.reverse(); return p; };
    for(let t=0;t<NS;t++){ let p1=0,p2=0; for(let j=0;j<4;j++){ n[j]=S[4*t+j]; if(g1[n[j]]>0) p1++; if(g2[n[j]]>0) p2++; }
      if(p2===0||p1===0) continue;
      if(p1<4){ const p=iso(1); if(p) emit(p2<4? clip(p,2) : p,0); }
      if(p2<4){ const p=iso(2); if(p) emit(p1<4? clip(p,1) : p,1); } } }
  const inside=new Uint8Array(NP); for(let i=0;i<NP;i++) inside[i]=g1[i]>0&&g2[i]>0;
  return {vn, vw, vx, tri, grp, inside};
}
function smooth(nv){            // Taubin smoothing of the iso-surface (vertices on no other face)
  const fixed=new Uint8Array(nv), deg=new Int32Array(nv+1);
  for(let t=0;t<nt;t++) for(let j=0;j<3;j++){ const v=TRI[3*t+j]; if(GRP[t]) fixed[v]=1; deg[v+1]+=2; }
  for(let i=0;i<nv;i++) deg[i+1]+=deg[i];
  const nb=new Int32Array(deg[nv]), fill=deg.slice(0,nv);
  for(let t=0;t<nt;t++) for(let j=0;j<3;j++){ const v=TRI[3*t+j]; nb[fill[v]++]=TRI[3*t+(j+1)%3]; nb[fill[v]++]=TRI[3*t+(j+2)%3]; }
  const tmp=new Float32Array(3*nv);
  for(let it=0;it<12;it++){ const lam= it%2===0? 0.5 : -0.53;
    for(let i=0;i<nv;i++){ const o=3*i; tmp[o]=BASE[o]; tmp[o+1]=BASE[o+1]; tmp[o+2]=BASE[o+2];
      if(fixed[i]||deg[i+1]===deg[i]) continue; let x=0,y=0,z=0; const m=deg[i+1]-deg[i];
      for(let k=deg[i];k<deg[i+1];k++){ const q=3*nb[k]; x+=BASE[q]; y+=BASE[q+1]; z+=BASE[q+2]; }
      tmp[o]+=lam*(x/m-BASE[o]); tmp[o+1]+=lam*(y/m-BASE[o+1]); tmp[o+2]+=lam*(z/m-BASE[o+2]); }
    BASE.set(tmp); }
}
// ---- WebGL
const cv=$('gl'); const gl=cv.getContext('webgl',{preserveDrawingBuffer:true,antialias:true});
if(!gl){ $('help').textContent='WebGL is not available in this browser.'; }
function sh(type,src){ const s=gl.createShader(type); gl.shaderSource(s,src); gl.compileShader(s); if(!gl.getShaderParameter(s,gl.COMPILE_STATUS)) throw gl.getShaderInfoLog(s); return s; }
function prog(vs,fs){ const p=gl.createProgram(); gl.attachShader(p,sh(gl.VERTEX_SHADER,vs)); gl.attachShader(p,sh(gl.FRAGMENT_SHADER,fs)); gl.linkProgram(p); return p; }
const P=gl&&prog(`attribute vec3 p;attribute vec3 n;attribute float s;uniform mat4 M;uniform mat3 R;varying vec3 vn;varying float vs;
 void main(){gl_Position=M*vec4(p,1.0);vn=R*n;vs=s;}`,
 `precision highp float;varying vec3 vn;varying float vs;uniform sampler2D cm;uniform float flat_;
 void main(){vec3 n=normalize(vn);if(n.z<0.0)n=-n;
 vec3 b=vs<-0.5?vec3(0.70,0.73,0.78):texture2D(cm,vec2(clamp(vs,0.0,1.0)*0.996+0.002,0.5)).rgb;
 vec3 L=normalize(vec3(-0.35,0.5,0.8));vec3 H=normalize(L+vec3(0.0,0.0,1.0));
 float d=0.32+0.43*max(dot(n,L),0.0)+0.30*n.z;float sp=0.16*pow(max(dot(n,H),0.0),40.0);
 vec3 c=flat_>0.5?b:b*d+sp;gl_FragColor=vec4(min(c,vec3(1.0)),1.0);}`);
const PK=gl&&prog(`attribute vec3 p;attribute vec3 c;uniform mat4 M;varying vec3 vc;void main(){gl_Position=M*vec4(p,1.0);vc=c;}`,
 `precision mediump float;varying vec3 vc;void main(){gl_FragColor=vec4(vc,1.0);}`);
const PE=gl&&prog(`attribute vec3 p;uniform mat4 M;void main(){gl_Position=M*vec4(p,1.0);gl_Position.z-=0.0005*gl_Position.w;}`,
 `precision mediump float;void main(){gl_FragColor=vec4(0.1,0.12,0.16,0.45);}`);
const buf={p:gl&&gl.createBuffer(),n:gl&&gl.createBuffer(),s:gl&&gl.createBuffer(),k:gl&&gl.createBuffer(),e:gl&&gl.createBuffer()};
if(gl){ const tex=gl.createTexture(), px=new Uint8Array(4*256);
  for(let i=0;i<256;i++){ const c=cmap(i/255); px.set([c[0]*255+0.5|0,c[1]*255+0.5|0,c[2]*255+0.5|0,255],4*i); }
  gl.bindTexture(gl.TEXTURE_2D,tex); gl.texImage2D(gl.TEXTURE_2D,0,gl.RGBA,256,1,0,gl.RGBA,gl.UNSIGNED_BYTE,px);
  gl.texParameteri(gl.TEXTURE_2D,gl.TEXTURE_MIN_FILTER,gl.LINEAR); gl.texParameteri(gl.TEXTURE_2D,gl.TEXTURE_MAG_FILTER,gl.LINEAR);
  gl.texParameteri(gl.TEXTURE_2D,gl.TEXTURE_WRAP_S,gl.CLAMP_TO_EDGE); gl.texParameteri(gl.TEXTURE_2D,gl.TEXTURE_WRAP_T,gl.CLAMP_TO_EDGE); }
function rebuild(){ const s=surface(), n0=s.vx.length/3, re=new Int32Array(n0).fill(-1);
  TRI=Int32Array.from(s.tri); GRP=Uint8Array.from(s.grp); nt=GRP.length; INSIDE=s.inside;
  let nv=0; for(let i=0;i<TRI.length;i++){ const v=TRI[i]; if(re[v]<0) re[v]=nv++; TRI[i]=re[v]; }   // drop unused vertices
  NV=nv; VN=new Int32Array(4*nv); VW=new Float32Array(4*nv); BASE=new Float32Array(3*nv);
  for(let i=0;i<n0;i++){ const r=re[i]; if(r<0) continue; for(let j=0;j<4;j++){ VN[4*r+j]=s.vn[4*i+j]; VW[4*r+j]=s.vw[4*i+j]; }
    for(let k=0;k<3;k++) BASE[3*r+k]=s.vx[3*i+k]; }
  if(full&&dim3) smooth(nv);
  const pk=new Float32Array(9*nt);
  for(let t=0;t<nt;t++){ const id=t+1, c=[(id&255)/255,((id>>8)&255)/255,((id>>16)&255)/255]; for(let j=0;j<3;j++) pk.set(c,9*t+3*j); }
  if(gl){ gl.bindBuffer(gl.ARRAY_BUFFER,buf.k); gl.bufferData(gl.ARRAY_BUFFER,pk,gl.STATIC_DRAW); }
  place(); recolor(); }
let pos=null;
function place(){ if(!gl||!TRI) return; const nv=NV, sc=st.def*autoScale, V=BASE.slice();
  if(DISP&&sc) for(let i=0;i<nv;i++) for(let j=0;j<4;j++){ const w=sc*VW[4*i+j], n=3*VN[4*i+j]; if(w) for(let k=0;k<3;k++) V[3*i+k]+=w*DISP[n+k]; }
  // face normals, then per-corner normals averaged over the faces of the same kind around the
  // vertex that meet at less than ~50 degrees (sharp edges of the part stay sharp)
  const fn=new Float32Array(3*nt), deg=new Int32Array(nv+1);
  for(let t=0;t<nt;t++){ const a=3*TRI[3*t], b=3*TRI[3*t+1], c=3*TRI[3*t+2];
    const u0=V[b]-V[a],u1=V[b+1]-V[a+1],u2=V[b+2]-V[a+2], w0=V[c]-V[a],w1=V[c+1]-V[a+1],w2=V[c+2]-V[a+2];
    fn[3*t]=u1*w2-u2*w1; fn[3*t+1]=u2*w0-u0*w2; fn[3*t+2]=u0*w1-u1*w0;
    for(let j=0;j<3;j++) deg[TRI[3*t+j]+1]++; }
  for(let i=0;i<nv;i++) deg[i+1]+=deg[i];
  const inc=new Int32Array(deg[nv]), fill=deg.slice(0,nv);
  for(let t=0;t<nt;t++) for(let j=0;j<3;j++) inc[fill[TRI[3*t+j]]++]=t;
  pos=new Float32Array(9*nt); const nrm=new Float32Array(9*nt);
  for(let t=0;t<nt;t++){ const f0=fn[3*t],f1=fn[3*t+1],f2=fn[3*t+2], L=Math.hypot(f0,f1,f2)||1;
    for(let j=0;j<3;j++){ const v=TRI[3*t+j]; let x=0,y=0,z=0;
      if(!dim3){ z=1; } else for(let k=deg[v];k<deg[v+1];k++){ const q=inc[k]; if(GRP[q]!==GRP[t]) continue;
        const g0=fn[3*q],g1=fn[3*q+1],g2=fn[3*q+2], M=Math.hypot(g0,g1,g2)||1;
        if((f0*g0+f1*g1+f2*g2)/(L*M)>0.64){ x+=g0; y+=g1; z+=g2; } }
      const o=9*t+3*j; pos[o]=V[3*v]; pos[o+1]=V[3*v+1]; pos[o+2]=V[3*v+2]; nrm[o]=x; nrm[o+1]=y; nrm[o+2]=z; } }
  gl.bindBuffer(gl.ARRAY_BUFFER,buf.p); gl.bufferData(gl.ARRAY_BUFFER,pos,gl.STATIC_DRAW);
  gl.bindBuffer(gl.ARRAY_BUFFER,buf.n); gl.bufferData(gl.ARRAY_BUFFER,nrm,gl.STATIC_DRAW);
  const E=new Float32Array(18*nt), q=[0,1,1,2,2,0];
  for(let t=0;t<nt;t++){ const o=9*t; for(let j=0;j<6;j++) E.set(pos.subarray(o+3*q[j],o+3*q[j]+3),18*t+3*j); }
  gl.bindBuffer(gl.ARRAY_BUFFER,buf.e); gl.bufferData(gl.ARRAY_BUFFER,E,gl.STATIC_DRAW); }
function at(f,v){ const o=4*v; return VW[o]*f[VN[o]]+VW[o+1]*f[VN[o+1]]+VW[o+2]*f[VN[o+2]]+VW[o+3]*f[VN[o+3]]; }
function recolor(){ const f=F[st.field], span=(st.cmax-st.cmin)||1, sv=new Float32Array(3*nt);
  for(let t=0;t<nt;t++) for(let j=0;j<3;j++) sv[3*t+j]= f? (at(f.v,TRI[3*t+j])-st.cmin)/span : -1;
  if(gl){ gl.bindBuffer(gl.ARRAY_BUFFER,buf.s); gl.bufferData(gl.ARRAY_BUFFER,sv,gl.STATIC_DRAW); }
  drawBar(); draw(); }
// ---- camera
let q=[0,0,0,1], dist=1.6*diag, pan=[0,0];
function qmul(a,b){ return [a[3]*b[0]+a[0]*b[3]+a[1]*b[2]-a[2]*b[1],a[3]*b[1]-a[0]*b[2]+a[1]*b[3]+a[2]*b[0],a[3]*b[2]+a[0]*b[1]-a[1]*b[0]+a[2]*b[3],a[3]*b[3]-a[0]*b[0]-a[1]*b[1]-a[2]*b[2]]; }
function qaxis(ax,ang){ const s=Math.sin(ang/2); return [ax[0]*s,ax[1]*s,ax[2]*s,Math.cos(ang/2)]; }
function qmat(a){ const [x,y,z,w]=a; return [1-2*(y*y+z*z),2*(x*y+z*w),2*(x*z-y*w),2*(x*y-z*w),1-2*(x*x+z*z),2*(y*z+x*w),2*(x*z+y*w),2*(y*z-x*w),1-2*(x*x+y*y)]; }
function preset(v){ if(!dim3){ q=[0,0,0,1]; } else if(v==='x') q=qmul(qaxis([0,1,0],-Math.PI/2),qaxis([1,0,0],-Math.PI/2));
  else if(v==='y') q=qaxis([1,0,0],-Math.PI/2); else if(v==='z') q=[0,0,0,1];
  else q=qmul(qaxis([1,0,0],-1.05),qaxis([0,0,1],-0.75)); dist=1.6*diag; pan=[0,0]; draw(); }
document.querySelectorAll('button[data-v]').forEach(b=>b.onclick=()=>preset(b.dataset.v));
function matrices(){ const w=cv.width,h=cv.height, R=qmat(q), asp=w/h, f=1/Math.tan(Math.PI/12), near=dist/50, far=dist*50;
  const m=new Float32Array(16); for(let i=0;i<3;i++) for(let j=0;j<3;j++) m[4*j+i]=R[3*j+i];
  const t=[0,1,2].map(i=>-(R[i]*ctr[0]+R[3+i]*ctr[1]+R[6+i]*ctr[2])); m[12]=t[0]+pan[0]; m[13]=t[1]+pan[1]; m[14]=t[2]-dist; m[15]=1;
  const p=new Float32Array([f/asp,0,0,0, 0,f,0,0, 0,0,(far+near)/(near-far),-1, 0,0,2*far*near/(near-far),0]);
  const M=new Float32Array(16); for(let i=0;i<4;i++) for(let j=0;j<4;j++){ let s=0; for(let k=0;k<4;k++) s+=p[4*k+i]*m[4*j+k]; M[4*j+i]=s; }
  return {M, R:new Float32Array(R)}; }
function attr(p,name,b,n){ const l=gl.getAttribLocation(p,name); if(l<0) return; gl.bindBuffer(gl.ARRAY_BUFFER,b); gl.enableVertexAttribArray(l); gl.vertexAttribPointer(l,n||3,gl.FLOAT,false,0,0); }
function off(p,name){ const l=gl.getAttribLocation(p,name); if(l>=0) gl.disableVertexAttribArray(l); }
function resize(){ const r=window.devicePixelRatio||1, w=Math.round(cv.clientWidth*r), h=Math.round(cv.clientHeight*r); if(cv.width!==w||cv.height!==h){ cv.width=w; cv.height=h; } }
function draw(){ if(!gl||!pos) return; resize(); gl.viewport(0,0,cv.width,cv.height); gl.clearColor(1,1,1,1); gl.clear(gl.COLOR_BUFFER_BIT|gl.DEPTH_BUFFER_BIT); gl.enable(gl.DEPTH_TEST);
  const {M,R}=matrices(); gl.useProgram(P); attr(P,'p',buf.p); attr(P,'n',buf.n); attr(P,'s',buf.s,1);
  gl.uniformMatrix4fv(gl.getUniformLocation(P,'M'),false,M); gl.uniformMatrix3fv(gl.getUniformLocation(P,'R'),false,R);
  gl.uniform1i(gl.getUniformLocation(P,'cm'),0); gl.uniform1f(gl.getUniformLocation(P,'flat_'),dim3?0:1);
  gl.enable(gl.POLYGON_OFFSET_FILL); gl.polygonOffset(1,1); gl.drawArrays(gl.TRIANGLES,0,3*nt); gl.disable(gl.POLYGON_OFFSET_FILL);
  off(P,'n'); off(P,'s');
  if(st.edges){ gl.useProgram(PE); attr(PE,'p',buf.e); gl.uniformMatrix4fv(gl.getUniformLocation(PE,'M'),false,M); gl.enable(gl.BLEND); gl.blendFunc(gl.SRC_ALPHA,gl.ONE_MINUS_SRC_ALPHA); gl.drawArrays(gl.LINES,0,6*nt); gl.disable(gl.BLEND); } }
function pick(x,y){ if(!gl||!pos) return -1; const {M}=matrices(); gl.disable(gl.BLEND); gl.clearColor(0,0,0,1); gl.clear(gl.COLOR_BUFFER_BIT|gl.DEPTH_BUFFER_BIT);
  gl.useProgram(PK); attr(PK,'p',buf.p); attr(PK,'c',buf.k); gl.uniformMatrix4fv(gl.getUniformLocation(PK,'M'),false,M); gl.drawArrays(gl.TRIANGLES,0,3*nt); off(PK,'c');
  const px=new Uint8Array(4); gl.readPixels(x,y,1,1,gl.RGBA,gl.UNSIGNED_BYTE,px); draw(); return (px[0]|(px[1]<<8)|(px[2]<<16))-1; }
// ---- colour bar
function drawBar(){ const c=$('cbar'), g=c.getContext('2d'), w=c.width, pad=14; g.clearRect(0,0,w,c.height); const f=F[st.field];
  $('bar_t').textContent=f? title(f) : ''; if(!f) return;
  for(let i=pad;i<w-pad;i++){ const k=cmap((i-pad)/(w-2*pad-1)); g.fillStyle=`rgb(${k[0]*255|0},${k[1]*255|0},${k[2]*255|0})`; g.fillRect(i,0,1,14); }
  g.fillStyle='#1d2433'; g.font='11px system-ui,sans-serif'; g.textBaseline='top';
  for(let i=0;i<5;i++){ const x=pad+i*(w-2*pad)/4, s=fmt(st.cmin+i*(st.cmax-st.cmin)/4), tw=g.measureText(s).width;
    g.fillRect(Math.round(x)-0.5,14,1,4); g.fillText(s,Math.min(w-tw,Math.max(0,x-tw/2)),21); } }
// ---- mouse
let drag=null; cv.addEventListener('contextmenu',e=>e.preventDefault());
cv.addEventListener('mousedown',e=>{ drag={x:e.clientX,y:e.clientY,pan:e.button===2||e.shiftKey}; cv.style.cursor='grabbing'; });
window.addEventListener('mouseup',()=>{ drag=null; cv.style.cursor='grab'; });
window.addEventListener('mousemove',e=>{ if(drag){ const dx=e.clientX-drag.x, dy=e.clientY-drag.y; drag.x=e.clientX; drag.y=e.clientY;
    if(drag.pan||!dim3){ const s=dist*0.54/cv.clientHeight; pan[0]+=dx*s; pan[1]-=dy*s; }
    else { const a=Math.hypot(dx,dy); if(a>0) q=qmul(qaxis([dy/a,dx/a,0],a*0.01),q); }
    draw(); return; }
  const r=cv.getBoundingClientRect(); if(e.clientX<r.left||e.clientX>r.right||e.clientY<r.top||e.clientY>r.bottom){ $('tip').style.display='none'; return; }
  const k=window.devicePixelRatio||1, t=pick(Math.round((e.clientX-r.left)*k), Math.round((r.bottom-e.clientY)*k));
  const tip=$('tip'); if(t<0||t>=nt||!F[st.field]){ tip.style.display='none'; return; }
  const f=F[st.field], mean=a=>(at(a,TRI[3*t])+at(a,TRI[3*t+1])+at(a,TRI[3*t+2]))/3;
  tip.textContent=fmt(mean(f.v))+(f.unit?' '+f.unit:'')+(RHO?'   (density '+fmt(mean(RHO))+')':'');
  tip.style.left=(e.clientX-r.left+14)+'px'; tip.style.top=(e.clientY-r.top+10)+'px'; tip.style.display='block'; });
cv.addEventListener('wheel',e=>{ e.preventDefault(); dist*=Math.exp(0.0012*e.deltaY); draw(); },{passive:false});
window.addEventListener('resize',draw);
$('png').onclick=()=>{ draw(); const a=document.createElement('a'); a.download='adaptosop_view.png'; a.href=cv.toDataURL('image/png'); a.click(); };
preset(dim3?'iso':'z'); rebuild(); setRange(false); recolor();
window.adaptosopViewer={triangles:()=>nt, state:st};
"""
