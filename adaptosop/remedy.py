# Copyright (c) 2026 D. Nguyen Kien. Part of AdaptOSOP, released under the MIT License (see LICENSE).
"""What to change when a topology optimization ends infeasible.

A run with a volume limit and a stress (or compliance) limit can be infeasible by
construction: no design with that much material meets the other limit. Retrying with another
optimizer or mesh cannot help, and the user needs numbers, not a general hint. After an
infeasible attempt :func:`volume_needed` solves the companion problem

    minimise V(x)   subject to the same stress / compliance limits

on a uniform mesh (MMA, no export, no retries). Its volume says how much material the limits
need. :func:`remedies` turns that into concrete advice:

- raise the volume limit to about V_needed (with a 5% margin); or
- keep the volume limit and raise the violated limit to about the value the infeasible design
  reached (the best design found for that volume).

``optimization.on_infeasible`` selects what happens:

- ``"suggest"`` (default): solve the companion problem and report the advice (results.json:
  ``remedy``); when it shows that the limits need clearly more material than allowed
  (V_needed > 1.1 x the volume limit), the retries with other optimizers or meshes are skipped;
- ``"relax_volume"``: as ``"suggest"``, then run the problem again with the volume limit raised
  to the suggested value and return that design (the attempt is listed; the volume limit
  in the result is the raised one). If the pre-flight check already shows that the limit asks for
  a large stress reduction, the companion problem is solved first and the doomed run is skipped;
- ``"none"``: only the general diagnosis (no extra solve).
"""
from __future__ import annotations

import copy
import os
import time

ON_INFEASIBLE = ("suggest", "relax_volume", "none")
# constraint types the companion minimum-volume problem can carry (frequency and buckling
# responses are left out: a minimum-volume run with them is slow and fragile)
COMPANION_TYPES = ("stress", "compliance")
MARGIN = 1.05             # suggested volume limit = margin x the volume of the companion design
HOPELESS = 1.1            # companion volume above this x the limit: the problem is infeasible by construction


def mode(opt: dict) -> str:
    m = opt.get("on_infeasible", "suggest")
    if m not in ON_INFEASIBLE:
        raise ValueError(f"optimization.on_infeasible must be one of {ON_INFEASIBLE}")
    return m


def _volume_limit(opt: dict):
    for c in opt.get("constraints", []) or []:
        if c.get("type") == "volume":
            return float(c["limit"])
    return float(opt["volfrac"]) if "volfrac" in opt else None


def applicable(project: dict) -> bool:
    """A volume limit together with at least one stress / compliance limit, gradient-based method."""
    from .workflow import NLP_METHODS, _topology_kind
    opt = project.get("optimization") or {}
    if opt.get("type") != "topology":
        return False
    _, method = _topology_kind(opt)
    if method not in NLP_METHODS or opt.get("objective", "compliance") in ("volume",):
        return False
    cons = opt.get("constraints", []) or []
    return _volume_limit(opt) is not None and any(c.get("type") in COMPANION_TYPES for c in cons)


def companion_project(project: dict) -> dict:
    """The minimum-volume problem with the same stress / compliance limits (uniform mesh, MMA)."""
    p = copy.deepcopy(project)
    o = p["optimization"]
    cons = [dict(c) for c in o.get("constraints", []) if c.get("type") in COMPANION_TYPES]
    for k in ("volfrac", "constraints", "objective", "adaptive", "export", "retry", "preflight", "on_infeasible",
              "outer", "inner_iter", "move", "x0", "hessian", "fallback"):
        o.pop(k, None)
    o.update(objective="volume", constraints=cons, method="mma", adaptive=False, retry=0, preflight=False,
             on_infeasible="none")
    p["name"] = f"{p.get('name', 'project')}__min_volume"
    return p


def volume_needed(project: dict, outdir: str, verbose: bool = False) -> dict:
    """Solve the companion problem; ``{"volume": V, "feasible": bool, "time_s": t, "constraints": [...]}``."""
    from .workflow import _run_once
    t = time.perf_counter()
    p = companion_project(project)
    s = _run_once(p, outdir, verbose)
    r = s["results"]
    return {"volume": float(r["volume_fraction"]), "feasible": bool(r.get("feasible")),
            "constraints": r.get("constraints", []), "time_s": round(time.perf_counter() - t, 1),
            "dir": outdir}


def remedies(project: dict, results: dict, need: dict | None, relaxed: float | None = None) -> dict:
    """Concrete advice for an infeasible result (``results`` of the best attempt for the original
    limits), the minimum-volume solve ``need`` and the volume limit ``relaxed`` that AdaptOSOP used
    instead (on_infeasible 'relax_volume')."""
    opt = project["optimization"]
    vlim = _volume_limit(opt)
    out = {"volume_limit": vlim, "options": []}
    bad = [c for c in results.get("constraints", []) if not c.get("satisfied", True) and c["type"] != "volume"]
    if need is not None:
        out["companion"] = {k: v for k, v in need.items() if k != "dir"}
        if need["feasible"]:
            vs = min(1.0, round(MARGIN * need["volume"], 3))
            out["volume_needed"] = need["volume"]
            out["suggested_volume_limit"] = vs
            out["infeasible_by_construction"] = bool(need["volume"] > HOPELESS * vlim)
            what = (f"the lightest design that meets the {' and '.join(c['type'] for c in need['constraints'])} "
                    f"limit(s) uses {need['volume']:.3f} of the volume (minimum-volume run on a uniform mesh; with "
                    "the adaptive mesh the value can differ by a few percent)")
            if relaxed is not None:
                out["options"].append(f"AdaptOSOP raised the volume limit from {vlim:g} to {relaxed:g} "
                                      f"(on_infeasible 'relax_volume'): {what}.")
            else:
                out["options"].append(f"Raise the volume limit from {vlim:g} to about {vs:g}: {what}. "
                                      "Set \"on_infeasible\": \"relax_volume\" to let AdaptOSOP do this.")
        else:
            out["infeasible_by_construction"] = True
            out["options"].append("Even the minimum-volume design does not meet the limit(s): the limit is below what "
                                  "this geometry, load and mesh allow (often a stress singularity at a re-entrant corner "
                                  "or a point load). Raise the limit, round sharp corners, or spread the load.")
    for c in bad:
        if c["type"] in ("stress", "compliance"):
            out["options"].append(f"Or keep the volume limit {vlim:g} and raise the {c['type']} limit from {c['limit']:.4g} "
                                  f"to about {1.05 * c['value']:.4g} (the best design found for this volume reaches "
                                  f"{c['value']:.4g}).")
        elif c["type"] in ("frequency", "buckling"):
            out["options"].append(f"Or keep the volume limit {vlim:g} and lower the {c['type']} limit from {c['limit']:.4g} "
                                  f"to about {0.95 * c['value']:.4g} (the best design found reaches {c['value']:.4g}).")
    return out


def relaxed_project(project: dict, volume: float) -> dict:
    """The project with the volume limit raised to ``volume``."""
    p = copy.deepcopy(project)
    o = p["optimization"]
    if "volfrac" in o and not any(c.get("type") == "volume" for c in o.get("constraints", []) or []):
        o["volfrac"] = volume
    for c in o.get("constraints", []) or []:
        if c.get("type") == "volume":
            c["limit"] = volume
    return p


def companion_dir(outdir: str) -> str:
    return os.path.join(outdir, "remedy_min_volume")
