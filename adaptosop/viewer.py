# Copyright (c) 2026 D. Nguyen Kien. Part of AdaptOSOP, released under the MIT License (see LICENSE).
"""Interactive result viewer on PyVista (``adaptosop view RESULT_DIR``).

PyVista (MIT) is a Python interface to VTK, the visualization library that ParaView is built on.
The viewer opens ``results.vtu`` of a result folder:

* field: von Mises stress of the solid material, displacement, density, ... (key ``f``: next);
  colour range from the minimum to the 99th percentile for stresses, otherwise the full range;
* density threshold slider (default 0.5): only the solid material is shown;
* deformed shape with a scale-factor slider;
* section: key ``c`` adds a cut plane that can be dragged and rotated with the mouse;
* plot along a line: key ``l``, then pick two points on the model (matplotlib plot);
* key ``i``: save a picture (``--size`` and ``--transparent`` for figures in papers).

Without a display (``--screenshot``) one picture is written and no window is opened; ``--gif``
writes an animation of the deformation. PyVista is imported only here, so that the solver, the
command line and the MCP server work on machines without a display.
"""
from __future__ import annotations

import os

import numpy as np

STRESS_FIRST = ("von_mises_solid_nodal", "von_mises_solid", "von_mises", "displacement", "density",
                "temperature", "mode_1")


def _pv():
    try:
        import pyvista as pv
    except ImportError as exc:                       # pragma: no cover - pyvista is a dependency
        raise ImportError("the viewer needs PyVista: pip install pyvista") from exc
    return pv


def label(field: str, units: dict | None = None) -> str:
    """Readable name of a result field, with its unit."""
    from .report_html import label as _label
    return _label(field, units)


def units(path: str) -> dict:
    """Units of the results (from the project.json next to results.vtu; default N-mm-MPa)."""
    from .report_html import result_units
    return result_units(os.path.dirname(os.path.abspath(find_results(path))))


def colour_map():
    from .report_html import colour_map as _cm
    return _cm()


def find_results(path: str) -> str:
    """results.vtu of a result folder, or the given .vtu file."""
    if os.path.isdir(path):
        path = os.path.join(path, "results.vtu")
    if not os.path.exists(path):
        raise FileNotFoundError(f"no results.vtu at {path!r}: give a result folder of 'adaptosop run' or a .vtu file")
    return path


def load(path: str):
    """The result grid with 3D points and a 'displacement' vector of length 3 (2D results are
    padded), and the list of scalar fields that can be shown."""
    pv = _pv()
    grid = pv.read(find_results(path))
    for name in list(grid.point_data):
        a = np.asarray(grid.point_data[name])
        if a.ndim == 2 and a.shape[1] == 2:
            grid.point_data[name] = np.c_[a, np.zeros(len(a))]
    fields = [n for n in list(grid.point_data) + list(grid.cell_data)
              if n not in ("design_variable",)]
    rank = {n: i for i, n in enumerate(STRESS_FIRST)}
    fields.sort(key=lambda n: rank.get(n, len(STRESS_FIRST)))
    return grid, fields


def field_range(grid, name: str, p99: bool = False):
    """Colour range of a field over the shown dataset: the full range (as FreeCAD and
    results.html show it), or up to the 99th percentile (the maximum of a linear-elastic
    model is often a singular peak)."""
    a = np.asarray(grid.point_data[name] if name in grid.point_data else grid.cell_data[name])
    if a.ndim == 2:
        a = np.linalg.norm(a, axis=1)
    if a.size == 0:
        return 0.0, 1.0
    hi = float(np.percentile(a, 99)) if p99 else float(a.max())
    return float(a.min()), hi if hi > a.min() else float(a.max())


def build_mesh(grid, threshold: float | None = 0.5, scale: float = 0.0, section: str | None = None,
               section_pos: float = 0.5):
    """The dataset to draw: the region where the nodal density is >= threshold, cut smoothly
    through the elements (or whole elements with density >= threshold if the grid has only a
    cell density), warped by ``scale`` x displacement, cut by an axis-aligned plane
    (``section`` 'x', 'y' or 'z' at the fraction ``section_pos`` of the bounding box; the part
    beyond it is removed)."""
    m = grid
    if threshold is not None and "density_nodal" in grid.point_data:
        m = m.clip_scalar(scalars="density_nodal", value=threshold, invert=False)
    elif threshold is not None and "density" in grid.cell_data:
        m = m.threshold(threshold, scalars="density", preference="cell")
    if scale and "displacement" in m.point_data:
        m = m.warp_by_vector("displacement", factor=scale)
    if section:
        ax = "xyz".index(section)
        b = grid.bounds
        origin = list(grid.center)
        origin[ax] = b[2 * ax] + section_pos * (b[2 * ax + 1] - b[2 * ax])
        normal = [0.0, 0.0, 0.0]
        normal[ax] = 1.0
        m = m.clip(normal=normal, origin=origin)
    return m


def auto_scale(grid) -> float:
    """Deformation scale that makes the largest displacement 10% of the model size."""
    if "displacement" not in grid.point_data:
        return 0.0
    u = float(np.linalg.norm(np.asarray(grid.point_data["displacement"]), axis=1).max())
    return 0.1 * grid.length / u if u > 0 else 0.0


def screenshot(path: str, out: str, field: str | None = None, threshold: float | None = 0.5,
               scale: float | None = 0.0, section: str | None = None, section_pos: float = 0.5,
               size=(1600, 1000), transparent: bool = False, view: str = "iso") -> str:
    """Render one picture without a window."""
    pv = _pv()
    grid, fields = load(path)
    field = field or (fields[0] if fields else None)
    s = auto_scale(grid) if scale is None else scale
    p = pv.Plotter(off_screen=True, window_size=list(size))
    _add(p, grid, field, threshold, s, section, section_pos, units=units(path))
    _view(p, grid, view)
    p.screenshot(out, transparent_background=transparent)
    p.close()
    return out


def _surface(m):
    try:
        return m.extract_surface(algorithm="dataset_surface")
    except TypeError:                                  # older PyVista
        return m.extract_surface()


def _add(p, grid, field, threshold, scale, section, section_pos, name="model", units=None):
    m = build_mesh(grid, threshold, scale, section, section_pos)
    if m.n_cells == 0:
        return None
    kw = {}
    if field:
        kw = dict(scalars=field, clim=field_range(m, field), cmap=colour_map(),
                  scalar_bar_args={"title": label(field, units), "vertical": False})
    return p.add_mesh(_surface(m), name=name, show_edges=False, smooth_shading=True, split_sharp_edges=True,
                      specular=0.3, **kw)


def _view(p, grid, view):
    b = grid.bounds
    if abs(b[5] - b[4]) < 1e-12 or view == "z":     # 2D results
        p.view_xy()
    elif view == "x":
        p.view_yz()
    elif view == "y":
        p.view_xz()
    else:
        p.view_isometric()


def animate(path: str, out: str, field: str | None = None, threshold: float | None = 0.5,
            frames: int = 24, size=(1200, 800)) -> str:
    """GIF of the deformation (scale 0 -> auto -> 0)."""
    pv = _pv()
    grid, fields = load(path)
    field = field or (fields[0] if fields else None)
    s0 = auto_scale(grid)
    u = units(path)
    p = pv.Plotter(off_screen=True, window_size=list(size))
    p.open_gif(out)
    _view(p, grid, "iso")
    for k in range(frames):
        _add(p, grid, field, threshold, s0 * np.sin(np.pi * k / frames) ** 2, None, 0.5, units=u)
        if k == 0:
            _view(p, grid, "iso")
        p.write_frame()
    p.close()
    return out


def show(path: str, field: str | None = None, threshold: float = 0.5):   # pragma: no cover - needs a display
    """Open the interactive window."""
    pv = _pv()
    grid, fields = load(path)
    st = {"field": fields.index(field) if field in fields else 0, "thr": threshold, "scale": 0.0,
          "plane": None}
    s0 = auto_scale(grid)
    u = units(path)
    has_density = "density_nodal" in grid.point_data or "density" in grid.cell_data
    p = pv.Plotter(title=f"AdaptOSOP – {os.path.basename(os.path.dirname(find_results(path))) or path}")

    def redraw(*_):
        f = fields[st["field"]] if fields else None
        m = build_mesh(grid, st["thr"] if has_density else None, st["scale"])
        if st["plane"] is not None:
            m = m.clip(normal=st["plane"][0], origin=st["plane"][1])
        p.remove_actor("model")
        if m.n_cells:
            p.add_mesh(_surface(m), name="model", scalars=f, cmap=colour_map(),
                       clim=field_range(m, f) if f else None, smooth_shading=True, split_sharp_edges=True,
                       specular=0.3, scalar_bar_args={"title": label(f, u) if f else "", "vertical": False})
        p.add_text(f"field: {f}   [f] next field  [c] section  [l] plot along line  [i] picture",
                   position="upper_left", font_size=9, name="help")

    if has_density:
        p.add_slider_widget(lambda v: (st.__setitem__("thr", v), redraw()), [0.0, 1.0], value=threshold,
                            title="density threshold", pointa=(0.02, 0.1), pointb=(0.32, 0.1), style="modern")
    if s0 > 0:
        p.add_slider_widget(lambda v: (st.__setitem__("scale", v * s0), redraw()), [0.0, 3.0], value=0.0,
                            title="deformation (x auto)", pointa=(0.36, 0.1), pointb=(0.66, 0.1), style="modern")

    def next_field():
        st["field"] = (st["field"] + 1) % max(len(fields), 1)
        redraw()

    def section():
        if st["plane"] is None:
            st["plane"] = ((1.0, 0.0, 0.0), grid.center)
            p.add_plane_widget(lambda n, o: (st.__setitem__("plane", (n, o)), redraw()),
                               normal="x", origin=grid.center)
        else:
            st["plane"] = None
            p.clear_plane_widgets()
        redraw()

    pts = []

    def line_pick(point, *_):
        pts.append(np.asarray(point))
        if len(pts) == 2:
            import matplotlib.pyplot as plt
            f = fields[st["field"]]
            line = grid.sample_over_line(pts[0], pts[1], resolution=200)
            v = np.asarray(line[f])
            v = np.linalg.norm(v, axis=1) if v.ndim == 2 else v
            plt.figure()
            plt.plot(np.asarray(line["Distance"]), v)
            plt.xlabel("distance along the line")
            plt.ylabel(label(f, u))
            plt.show(block=False)
            pts.clear()
            p.disable_picking()

    def pick_line():
        pts.clear()
        p.enable_point_picking(callback=line_pick, show_message="pick two points", use_picker=True)

    p.add_key_event("f", next_field)
    p.add_key_event("c", section)
    p.add_key_event("l", pick_line)
    p.add_key_event("i", lambda: print("picture saved:", p.screenshot(f"adaptosop_view_{len(os.listdir('.'))}.png")))
    redraw()
    _view(p, grid, "iso")
    p.show()
