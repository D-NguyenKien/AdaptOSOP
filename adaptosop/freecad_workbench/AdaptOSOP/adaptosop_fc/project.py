# Copyright (c) 2026 D. Nguyen Kien. Part of AdaptOSOP, released under the MIT License (see LICENSE).
"""AdaptOSOP project files from a FreeCAD study (no FreeCAD import: tested without FreeCAD).

A *study* is a plain dict that the workbench fills from its document objects:

    {"name": "bracket", "step": "part.step", "unit": "mm",
     "material": {"E": 70000, "nu": 0.3, "rho": 2.7e-9},
     "mesh": {"h": 4.0},
     "problem": "compliance" | "compliance_stress" | "volume_stress",
     "volfrac": 0.3, "stress_limit": 150.0, "rmin": None, "method": "auto",
     "max_iter": 100, "export": True, "very_smooth": False, "adaptive": True,
     "supports": [{"name": "Support", "points": [[x, y, z], ...], "components": [0, 1, 2]}],
     "loads": [{"name": "Load", "points": [...], "type": "force", "vector": [0, 0, -1000], "area": 400.0}
               | {"name": "Pressure", "points": [...], "type": "pressure", "value": 1.5}]}

Faces are identified by one point on each face (``points``): AdaptOSOP picks the face of the
imported STEP that contains the point, independent of the face numbering of either program.
A total force is applied as a traction (force / area of the selected faces), so it is spread
over the faces by area.
"""
from __future__ import annotations

import re

PROBLEMS = {
    "compliance": "Minimum compliance (stiffest design) for a volume fraction",
    "compliance_stress": "Minimum compliance for a volume fraction, with a von Mises stress limit",
    "volume_stress": "Minimum volume with a von Mises stress limit",
}


def safe_name(name: str, used: set) -> str:
    """A set name for AdaptOSOP from a FreeCAD label: letters, digits and _ only, unique."""
    base = re.sub(r"[^A-Za-z0-9_]+", "_", name).strip("_") or "set"
    if base[0].isdigit():
        base = "s_" + base
    out, k = base, 2
    while out in used:
        out, k = f"{base}_{k}", k + 1
    used.add(out)
    return out


def check_study(study: dict) -> list:
    """Problems that prevent a run, as plain-language messages (empty list: ready)."""
    msg = []
    if not study.get("supports"):
        msg.append("Add at least one support (select faces, then 'Support').")
    if not study.get("loads"):
        msg.append("Add at least one load (select faces, then 'Load').")
    for s in study.get("supports", []):
        if not s.get("points"):
            msg.append(f"Support '{s['name']}' has no faces.")
        if not s.get("components"):
            msg.append(f"Support '{s['name']}' fixes no direction.")
    for ld in study.get("loads", []):
        if not ld.get("points"):
            msg.append(f"Load '{ld['name']}' has no faces.")
        if ld.get("type", "force") == "force":
            if not any(abs(float(v)) > 0 for v in ld.get("vector", [])):
                msg.append(f"Load '{ld['name']}' has a zero force.")
            if not ld.get("area", 0) > 0:
                msg.append(f"Load '{ld['name']}': the selected faces have no area.")
        elif not float(ld.get("value", 0)):
            msg.append(f"Load '{ld['name']}' has a zero pressure.")
    m = study.get("material", {})
    if not m.get("E", 0) > 0 or not -1 < m.get("nu", 0.3) < 0.5:
        msg.append("Material: E must be positive and Poisson's ratio between -1 and 0.5.")
    if not study.get("mesh", {}).get("h", 0) > 0:
        msg.append("Mesh size must be positive.")
    p = study.get("problem", "compliance")
    if p not in PROBLEMS:
        msg.append(f"Unknown problem {p!r}.")
    if p in ("compliance", "compliance_stress") and not 0 < study.get("volfrac", 0) < 1:
        msg.append("Volume fraction must be between 0 and 1.")
    if p in ("compliance_stress", "volume_stress") and not study.get("stress_limit", 0) > 0:
        msg.append("Set a positive stress limit.")
    return msg


def build_project(study: dict) -> dict:
    """The AdaptOSOP project dict of a study (see the module docstring)."""
    errors = check_study(study)
    if errors:
        raise ValueError(" ".join(errors))
    used: set = set()
    groups, bcs, loads = {}, [], []
    for s in study["supports"]:
        n = safe_name(s["name"], used)
        groups[n] = {"points": [list(map(float, p)) for p in s["points"]]}
        bcs.append({"set": n, "components": sorted(int(c) for c in s["components"])})
    for ld in study["loads"]:
        n = safe_name(ld["name"], used)
        groups[n] = {"points": [list(map(float, p)) for p in ld["points"]]}
        if ld.get("type", "force") == "force":
            a = float(ld["area"])
            loads.append({"type": "traction", "set": n, "vector": [float(v) / a for v in ld["vector"]]})
        else:
            loads.append({"type": "pressure", "set": n, "value": float(ld["value"])})
    h = float(study["mesh"]["h"])
    mat = {k: float(v) for k, v in study["material"].items() if k in ("E", "nu", "rho") and v is not None}
    opt = {"type": "topology", "rmin": float(study.get("rmin") or 2.0 * h)}
    p = study.get("problem", "compliance")
    method = study.get("method", "auto")
    if p == "compliance":
        opt.update({"volfrac": float(study["volfrac"]), "projection": True,
                    "max_iter": int(study.get("max_iter", 100))})
        if method not in ("auto", "simp"):
            opt.update({"method": method, "constraints": [{"type": "volume", "limit": float(study["volfrac"])}]})
            opt.pop("volfrac")
            opt.pop("max_iter")
    else:
        cons = [{"type": "stress", "limit": float(study["stress_limit"])}]
        if p == "compliance_stress":
            cons.insert(0, {"type": "volume", "limit": float(study["volfrac"])})
        else:
            opt["objective"] = "volume"
        opt.update({"method": "mma" if method in ("auto", "simp") else method, "constraints": cons,
                    "projection": True})
    if not study.get("adaptive", True):
        opt["adaptive"] = False
    if study.get("export", True):
        opt["export"] = {"formats": ["step", "stl"]}
        if study.get("very_smooth"):
            opt["export"]["very_smooth"] = True   # also design_smooth.step / .stl
    return {
        "name": safe_name(study.get("name", "study"), set()),
        "description": f"FreeCAD study: {PROBLEMS[p]}",
        "geometry": {"type": "cad_file", "path": study["step"], "groups": groups},
        "mesh": {"h": h},
        "material": mat,
        "boundary_conditions": bcs,
        "loads": loads,
        "optimization": opt,
    }


def summary(results: dict) -> list:
    """Lines for the report view from results.json of a run."""
    r = results.get("results", results)
    lines = []
    for key, label, fmt in (("compliance", "compliance", "{:.6g}"), ("volume_fraction", "volume fraction", "{:.3f}"),
                            ("max_von_mises", "max. von Mises stress", "{:.4g}"), ("feasible", "feasible", "{}"),
                            ("iterations", "iterations", "{}")):
        if r.get(key) is not None:
            lines.append(f"{label}: " + fmt.format(r[key]))
    for c in r.get("constraints", []) or []:
        if isinstance(c, dict) and "value" in c:
            ok = "met" if c.get("satisfied") else "VIOLATED"
            lines.append(f"constraint {c.get('type', '')}: {c['value']:.4g} (limit {c.get('limit', 0):.4g}, {ok})")
    diag = r.get("diagnosis") or {}
    if diag.get("message"):
        lines.append("problem: " + diag["message"])
    if diag.get("advice"):
        lines.append("what to do: " + diag["advice"])
    ex = r.get("export") or {}
    if ex:
        lines.append(f"design exported: {', '.join(ex.get('files', {}).values())} "
                     f"({ex.get('curves', '')} STEP, volume fraction {ex.get('volume_fraction', 0):.3f})")
    es = r.get("export_smooth") or {}
    if es:
        lines.append(f"very smooth design: {', '.join(es.get('files', {}).values())} "
                     f"({es.get('curves', '')} STEP, volume fraction {es.get('volume_fraction', 0):.3f})")
    if results.get("runtime_s") is not None:
        lines.append(f"run time: {results['runtime_s']:.0f} s")
    return lines
