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
# faces of the corner connectivity, outward for positively oriented elements
TET_FACES = [(0, 2, 1), (0, 1, 3), (1, 2, 3), (0, 3, 2)]
HEX_FACES = [(0, 3, 2, 1), (4, 5, 6, 7), (0, 1, 5, 4), (1, 2, 6, 5), (2, 3, 7, 6), (3, 0, 4, 7)]
LABELS = {"von_mises_solid": "von Mises stress (solid material)", "von_mises": "von Mises stress",
          "von_mises_solid_nodal": "von Mises stress (solid, nodal)", "density": "density",
          "density_nodal": "density (nodal average)",
          "displacement": "displacement magnitude", "temperature": "temperature",
          "mode_1": "mode 1 (magnitude)", "design_variable": "design variable"}
PREFERRED = ("von_mises_solid", "von_mises", "displacement", "density", "temperature")


def _b64(a, dtype) -> str:
    return base64.b64encode(np.ascontiguousarray(a, dtype=dtype).tobytes()).decode("ascii")


def _surface(mesh: Mesh, active: np.ndarray):
    """Boundary triangles (corner node ids, owning cell) of the active cells of a 3D mesh."""
    kind = CELL_KIND[mesh.etype]
    E = mesh.corner_elements[active]
    cells = np.flatnonzero(active)
    if kind == "tet":
        faces = np.concatenate([E[:, list(f)] for f in TET_FACES])
        owner = np.tile(cells, len(TET_FACES))
    else:
        faces = np.concatenate([E[:, list(f)] for f in HEX_FACES])
        owner = np.tile(cells, len(HEX_FACES))
    key = np.sort(faces, axis=1)
    _, inv, cnt = np.unique(key, axis=0, return_inverse=True, return_counts=True)
    b = cnt[inv.ravel()] == 1
    faces, owner = faces[b], owner[b]
    if faces.shape[1] == 4:
        tri = np.concatenate([faces[:, [0, 1, 2]], faces[:, [0, 2, 3]]])
        owner = np.concatenate([owner, owner])
    else:
        tri = faces
    return tri, owner


def _fields(mesh: Mesh, cell_data: dict, point_data: dict):
    """[(name, label, 'cell'|'point', values float32)] of the scalar fields, preferred first, and
    the displacement (n, 3) if present."""
    out, disp = [], None
    for name, v in (cell_data or {}).items():
        v = np.asarray(v, float)
        if v.ndim == 1 and len(v) == mesh.n_elements:
            out.append((name, LABELS.get(name, name.replace("_", " ")), "cell", v))
    nn = len(mesh.nodes)
    for name, v in (point_data or {}).items():
        v = np.asarray(v, float)
        if v.ndim == 1 and len(v) == nn:
            out.append((name, LABELS.get(name, name.replace("_", " ")), "point", v))
        elif v.ndim == 2 and len(v) == nn:
            out.append((name, LABELS.get(name, name.replace("_", " ") + " (magnitude)"), "point",
                        np.linalg.norm(v, axis=1)))
            if name == "displacement":
                disp = np.zeros((nn, 3))
                disp[:, :v.shape[1]] = v
    rank = {n: i for i, n in enumerate(PREFERRED)}
    out.sort(key=lambda f: rank.get(f[0], len(PREFERRED)))
    return out, disp


def results_payload(mesh: Mesh, cell_data: dict | None = None, point_data: dict | None = None,
                    summary: dict | None = None, max_bytes: float = MAX_BYTES) -> dict:
    """The data of the page (JSON-serialisable; arrays base64-encoded)."""
    kind = CELL_KIND.get(mesh.etype)
    if kind is None:
        raise ValueError(f"results.html does not support element type {mesh.etype}")
    fields, disp = _fields(mesh, cell_data or {}, point_data or {})
    X = np.zeros((len(mesh.nodes), 3))
    X[:, :mesh.dim] = mesh.nodes
    E = mesh.corner_elements
    density = np.asarray(cell_data["density"], float) if cell_data and "density" in cell_data else None
    nbytes = X.size * 4 + E.size * 4 + sum(len(f[3]) for f in fields) * 4 + (0 if disp is None else disp.size * 4)
    mode = "full"
    if nbytes > max_bytes and mesh.dim == 3:
        mode = "surface"
        active = density >= 0.5 if density is not None else np.ones(mesh.n_elements, bool)
        tri, owner = _surface(mesh, active)
        used = np.unique(tri)
        remap = np.full(len(X), -1)
        remap[used] = np.arange(len(used))
        X, E, kind = X[used], remap[tri], "tri"
        fields = [(n, lab, loc, v[owner] if loc == "cell" else v[used]) for n, lab, loc, v in fields]
        disp = None if disp is None else disp[used]
        density = None if density is None else density[owner]
    data = {"version": 1, "dim": int(mesh.dim), "kind": kind, "mode": mode,
            "n_nodes": int(len(X)), "n_cells": int(len(E)), "nodes": _b64(X, np.float32),
            "cells": _b64(E, np.int32), "nen": int(E.shape[1]),
            "fields": [{"name": n, "label": lab, "loc": loc, "data": _b64(v, np.float32),
                        "min": float(np.min(v)), "max": float(np.max(v)),
                        "p99": float(np.percentile(v, 99))} for n, lab, loc, v in fields],
            "density": None if density is None else _b64(density, np.float32),
            "displacement": None if disp is None else _b64(disp, np.float32),
            "summary": summary or {}}
    return data


def write_results_html(path: str, mesh: Mesh, cell_data: dict | None = None, point_data: dict | None = None,
                       summary: dict | None = None, title: str = "AdaptOSOP results",
                       max_bytes: float = MAX_BYTES) -> str:
    """Write the self-contained viewer page and return its path."""
    data = results_payload(mesh, cell_data, point_data, summary, max_bytes)
    page = _TEMPLATE.replace("__TITLE__", html.escape(title)).replace(
        "__DATA__", json.dumps(data).replace("</", "<\\/")).replace("__SCRIPT__", _SCRIPT)
    with open(path, "w", encoding="utf-8") as f:
        f.write(page)
    return path


def summary_of(results_json: dict) -> dict:
    """The summary panel of the page from a results.json document."""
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
            s[label] = float(v)
    fm = results_json.get("final_mesh") or results_json.get("mesh") or {}
    if isinstance(fm, dict) and fm.get("n_elements"):
        s["elements"] = int(fm["n_elements"])
    return s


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
    summ = summary_of(rj)
    disp = pdata.get("displacement")
    if disp is not None:
        summ["max displacement"] = float(np.max(np.linalg.norm(np.asarray(disp, float), axis=1)))
    name = title or (f"AdaptOSOP – {rj['name']}" if rj.get("name") else "AdaptOSOP results")
    return write_results_html(os.path.join(outdir, "results.html"), mesh, cdata, pdata, summ, name, max_bytes)


_TEMPLATE = """<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>__TITLE__</title>
<!-- Written by AdaptOSOP (MIT License, Copyright (c) 2026 D. Nguyen Kien). The viewer below is
     part of AdaptOSOP; it uses no third-party code. The colour map is viridis (CC0, van der
     Walt, Smith and Firing). -->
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
 #bar .t{font-weight:600;margin-bottom:4px;max-width:220px}
 #tip{position:absolute;pointer-events:none;background:rgba(29,36,51,.9);color:#fff;padding:3px 7px;border-radius:4px;display:none;font-variant-numeric:tabular-nums}
 #help{position:absolute;left:12px;bottom:10px;color:#5b6475;font-size:12px}
 button{padding:4px 8px;margin-top:6px}
</style></head><body>
<div id="app"><div id="side">
 <h1>__TITLE__</h1><div class="sub">Interactive results &middot; AdaptOSOP</div>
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
  <label><input id="edges" type="checkbox"> element edges</label>
  <button id="png">save picture (PNG)</button>
 </fieldset>
 <fieldset><legend>Summary</legend><table id="sum"></table></fieldset>
 <div id="note"></div>
</div>
<div id="view"><canvas id="gl"></canvas><div id="bar"><div class="t" id="bar_t"></div><canvas id="cbar" width="220" height="44"></canvas></div>
<div id="tip"></div><div id="help">drag: rotate &middot; right-drag or shift-drag: pan &middot; wheel: zoom &middot; hover: value</div></div></div>
<script id="data" type="application/json">__DATA__</script>
<script>__SCRIPT__</script>
</body></html>
"""

_SCRIPT = r"""
"use strict";
const D = JSON.parse(document.getElementById('data').textContent);
function dec(b64, T){ if(!b64) return null; const s=atob(b64); const u=new Uint8Array(s.length); for(let i=0;i<s.length;i++) u[i]=s.charCodeAt(i); return new T(u.buffer); }
const X = dec(D.nodes, Float32Array), C = dec(D.cells, Int32Array), nen = D.nen;
const DENS = dec(D.density, Float32Array), DISP = dec(D.displacement, Float32Array);
const F = D.fields.map(f => ({...f, v: dec(f.data, Float32Array)}));
const VIR = [[68,1,84],[72,35,116],[64,67,135],[52,94,141],[41,120,142],[32,144,140],[34,167,132],[68,190,112],[121,209,81],[189,222,38],[253,231,37]];
function cmap(t){ t=Math.min(1,Math.max(0,t))*(VIR.length-1); const i=Math.min(VIR.length-2,Math.floor(t)), f=t-i, a=VIR[i], b=VIR[i+1];
  return [(a[0]+(b[0]-a[0])*f)/255,(a[1]+(b[1]-a[1])*f)/255,(a[2]+(b[2]-a[2])*f)/255]; }
const FACES = {tet:[[0,2,1],[0,1,3],[1,2,3],[0,3,2]], hex:[[0,3,2,1],[4,5,6,7],[0,1,5,4],[1,2,6,5],[2,3,7,6],[3,0,4,7]]};
// bounding box
const lo=[1e300,1e300,1e300], hi=[-1e300,-1e300,-1e300];
for(let i=0;i<D.n_nodes;i++) for(let k=0;k<3;k++){ const v=X[3*i+k]; if(v<lo[k]) lo[k]=v; if(v>hi[k]) hi[k]=v; }
const ctr=[0,1,2].map(k=>(lo[k]+hi[k])/2), diag=Math.hypot(hi[0]-lo[0],hi[1]-lo[1],hi[2]-lo[2])||1;
let umax=0; if(DISP) for(let i=0;i<D.n_nodes;i++) umax=Math.max(umax,Math.hypot(DISP[3*i],DISP[3*i+1],DISP[3*i+2]));
const autoScale = umax>0 ? 0.1*diag/umax : 0;
const st = {field:0, cmin:0, cmax:1, thr:0.5, axis:'', pos:0.5, flip:false, def:0, edges:false};
// ---- UI
const $=id=>document.getElementById(id);
F.forEach((f,i)=>{ const o=document.createElement('option'); o.value=i; o.textContent=f.label; $('field').appendChild(o); });
if(!F.length){ const o=document.createElement('option'); o.textContent='(no field)'; $('field').appendChild(o); }
if(!DENS || D.mode!=='full') $('fs_thr').style.display='none';
if(D.mode!=='full') $('fs_sec').style.display='none';
if(!DISP) $('fs_def').style.display='none';
if(D.mode==='surface'){ $('note').style.display='block'; $('note').textContent='Large model: this page holds only the surface of the solid material (density \u2265 0.5); the threshold and section tools are off. Use "adaptosop view" for the full model.'; }
const fmt=v=>{ if(v===0) return '0'; const a=Math.abs(v); return (a>=1e5||a<1e-3)? v.toExponential(3) : (+v.toPrecision(4)).toString(); };
const sum=D.summary||{}; for(const k in sum){ const tr=document.createElement('tr'); const v=sum[k];
  tr.innerHTML='<td></td><td class="v"></td>'; tr.children[0].textContent=k; tr.children[1].textContent=typeof v==='number'?fmt(v):String(v); $('sum').appendChild(tr); }
function setRange(p99){ const f=F[st.field]; if(!f) return; st.cmin=f.min; st.cmax=p99?f.p99:f.max; $('cmin').value=fmt(st.cmin); $('cmax').value=fmt(st.cmax); }
function pickDefaultRange(){ const f=F[st.field]; setRange(f && /von_mises/.test(f.name)); }
pickDefaultRange();
$('field').onchange=e=>{ st.field=+e.target.value; pickDefaultRange(); rebuild(); };
$('cmin').onchange=e=>{ st.cmin=+e.target.value; recolor(); }; $('cmax').onchange=e=>{ st.cmax=+e.target.value; recolor(); };
$('crange').onclick=()=>{ setRange(false); recolor(); }; $('c99').onclick=()=>{ setRange(true); recolor(); };
$('thr').oninput=e=>{ st.thr=+e.target.value; $('thr_v').textContent=st.thr.toFixed(2); rebuild(); };
$('sec_axis').onchange=e=>{ st.axis=e.target.value; rebuild(); }; $('sec_pos').oninput=e=>{ st.pos=+e.target.value; rebuild(); };
$('sec_flip').onchange=e=>{ st.flip=e.target.checked; rebuild(); };
$('def').oninput=e=>{ st.def=+e.target.value; $('def_v').textContent=(st.def*autoScale).toPrecision(3); rebuild(); };
$('edges').onchange=e=>{ st.edges=e.target.checked; draw(); };
// ---- geometry extraction
function active(){ const n=D.n_cells, a=new Uint8Array(n); const ax=st.axis===''?-1:+st.axis;
  const cut= ax>=0 ? lo[ax]+st.pos*(hi[ax]-lo[ax]) : 0;
  for(let e=0;e<n;e++){ if(DENS && D.mode==='full' && DENS[e]<st.thr) continue;
    if(ax>=0){ let c=0; for(let j=0;j<nen;j++) c+=X[3*C[e*nen+j]+ax]; c/=nen; if(st.flip? c<cut : c>cut) continue; }
    a[e]=1; } return a; }
let tris=null, owner=null; // triangles (node ids) and their cells
function extract(){ const a=active(), T=[], O=[];
  if(D.kind==='tri'||D.kind==='quad'){ for(let e=0;e<D.n_cells;e++){ if(!a[e]) continue; const b=e*nen;
      T.push(C[b],C[b+1],C[b+2]); O.push(e); if(D.kind==='quad'){ T.push(C[b],C[b+2],C[b+3]); O.push(e);} } }
  else { const fl=FACES[D.kind], m=new Map();
    for(let e=0;e<D.n_cells;e++){ if(!a[e]) continue; const b=e*nen;
      for(let q=0;q<fl.length;q++){ const f=fl[q].map(j=>C[b+j]); const s=f.slice().sort((x,y)=>x-y).join(',');
        if(m.has(s)) m.delete(s); else m.set(s,[f,e]); } }
    for(const [f,e] of m.values()){ T.push(f[0],f[1],f[2]); O.push(e); if(f.length===4){ T.push(f[0],f[2],f[3]); O.push(e);} } }
  tris=new Int32Array(T); owner=new Int32Array(O); }
// ---- WebGL
const cv=$('gl'); const gl=cv.getContext('webgl',{preserveDrawingBuffer:true,antialias:true});
if(!gl){ document.getElementById('help').textContent='WebGL is not available in this browser.'; }
function sh(type,src){ const s=gl.createShader(type); gl.shaderSource(s,src); gl.compileShader(s); if(!gl.getShaderParameter(s,gl.COMPILE_STATUS)) throw gl.getShaderInfoLog(s); return s; }
function prog(vs,fs){ const p=gl.createProgram(); gl.attachShader(p,sh(gl.VERTEX_SHADER,vs)); gl.attachShader(p,sh(gl.FRAGMENT_SHADER,fs)); gl.linkProgram(p); return p; }
const P=prog(`attribute vec3 p;attribute vec3 n;attribute vec3 c;uniform mat4 M;uniform mat3 R;varying vec3 vc;varying vec3 vn;
 void main(){gl_Position=M*vec4(p,1.0);vc=c;vn=R*n;}`,
 `precision mediump float;varying vec3 vc;varying vec3 vn;uniform float flat_;void main(){vec3 nn=normalize(vn);float d=abs(nn.z);
 float l=mix(0.35+0.65*d,1.0,flat_);gl_FragColor=vec4(vc*l+0.08*pow(d,24.0),1.0);}`);
const PK=prog(`attribute vec3 p;attribute vec3 c;uniform mat4 M;varying vec3 vc;void main(){gl_Position=M*vec4(p,1.0);vc=c;}`,
 `precision mediump float;varying vec3 vc;void main(){gl_FragColor=vec4(vc,1.0);}`);
const PE=prog(`attribute vec3 p;uniform mat4 M;void main(){gl_Position=M*vec4(p,1.0);gl_Position.z-=0.0005*gl_Position.w;}`,
 `precision mediump float;void main(){gl_FragColor=vec4(0.1,0.12,0.16,0.55);}`);
const buf={p:gl&&gl.createBuffer(),n:gl&&gl.createBuffer(),c:gl&&gl.createBuffer(),k:gl&&gl.createBuffer(),e:gl&&gl.createBuffer()};
let nv=0, ne_=0, pos=null;
function nodePos(i){ const s=st.def*autoScale; return [X[3*i]+(DISP?s*DISP[3*i]:0), X[3*i+1]+(DISP?s*DISP[3*i+1]:0), X[3*i+2]+(DISP?s*DISP[3*i+2]:0)]; }
function rebuild(){ extract(); const nt=owner.length; nv=3*nt; pos=new Float32Array(9*nt); const nrm=new Float32Array(9*nt), pk=new Float32Array(9*nt);
  for(let t=0;t<nt;t++){ const a=nodePos(tris[3*t]), b=nodePos(tris[3*t+1]), c=nodePos(tris[3*t+2]);
    const u=[b[0]-a[0],b[1]-a[1],b[2]-a[2]], v=[c[0]-a[0],c[1]-a[1],c[2]-a[2]];
    let n=[u[1]*v[2]-u[2]*v[1],u[2]*v[0]-u[0]*v[2],u[0]*v[1]-u[1]*v[0]]; const L=Math.hypot(...n)||1; n=n.map(x=>x/L);
    if(D.dim===2) n=[0,0,1];
    const id=t+1, r=(id&255)/255, g=((id>>8)&255)/255, bl=((id>>16)&255)/255;
    [a,b,c].forEach((q,j)=>{ pos.set(q,9*t+3*j); nrm.set(n,9*t+3*j); pk.set([r,g,bl],9*t+3*j); }); }
  gl.bindBuffer(gl.ARRAY_BUFFER,buf.p); gl.bufferData(gl.ARRAY_BUFFER,pos,gl.STATIC_DRAW);
  gl.bindBuffer(gl.ARRAY_BUFFER,buf.n); gl.bufferData(gl.ARRAY_BUFFER,nrm,gl.STATIC_DRAW);
  gl.bindBuffer(gl.ARRAY_BUFFER,buf.k); gl.bufferData(gl.ARRAY_BUFFER,pk,gl.STATIC_DRAW);
  const E=new Float32Array(18*nt); for(let t=0;t<nt;t++){ const o=9*t; const q=[0,1,1,2,2,0]; for(let j=0;j<6;j++) E.set(pos.subarray(o+3*q[j],o+3*q[j]+3),18*t+3*j); }
  ne_=6*nt; gl.bindBuffer(gl.ARRAY_BUFFER,buf.e); gl.bufferData(gl.ARRAY_BUFFER,E,gl.STATIC_DRAW);
  recolor(); }
function value(t,j){ const f=F[st.field]; if(!f) return 0; return f.loc==='cell'? f.v[owner[t]] : f.v[tris[3*t+j]]; }
function recolor(){ const nt=owner?owner.length:0, col=new Float32Array(9*nt), f=F[st.field], span=(st.cmax-st.cmin)||1;
  for(let t=0;t<nt;t++) for(let j=0;j<3;j++) col.set(f? cmap((value(t,j)-st.cmin)/span) : [0.55,0.62,0.75], 9*t+3*j);
  gl.bindBuffer(gl.ARRAY_BUFFER,buf.c); gl.bufferData(gl.ARRAY_BUFFER,col,gl.STATIC_DRAW); drawBar(); draw(); }
// ---- camera
let q=[0,0,0,1], dist=1.6*diag, pan=[0,0];
function qmul(a,b){ return [a[3]*b[0]+a[0]*b[3]+a[1]*b[2]-a[2]*b[1],a[3]*b[1]-a[0]*b[2]+a[1]*b[3]+a[2]*b[0],a[3]*b[2]+a[0]*b[1]-a[1]*b[0]+a[2]*b[3],a[3]*b[3]-a[0]*b[0]-a[1]*b[1]-a[2]*b[2]]; }
function qaxis(ax,ang){ const s=Math.sin(ang/2); return [ax[0]*s,ax[1]*s,ax[2]*s,Math.cos(ang/2)]; }
function qmat(a){ const [x,y,z,w]=a; return [1-2*(y*y+z*z),2*(x*y+z*w),2*(x*z-y*w),2*(x*y-z*w),1-2*(x*x+z*z),2*(y*z+x*w),2*(x*z+y*w),2*(y*z-x*w),1-2*(x*x+y*y)]; }
function preset(v){ if(D.dim===2){ q=[0,0,0,1]; } else if(v==='x') q=qmul(qaxis([0,1,0],-Math.PI/2),qaxis([1,0,0],-Math.PI/2));
  else if(v==='y') q=qaxis([1,0,0],-Math.PI/2); else if(v==='z') q=[0,0,0,1];
  else q=qmul(qaxis([1,0,0],-1.05),qaxis([0,0,1],-0.75)); dist=1.6*diag; pan=[0,0]; draw(); }
document.querySelectorAll('button[data-v]').forEach(b=>b.onclick=()=>preset(b.dataset.v));
function matrices(){ const w=cv.width,h=cv.height, R=qmat(q), asp=w/h, f=1/Math.tan(Math.PI/12), near=dist/50, far=dist*50;
  // model: translate -ctr, rotate R (column-major 3x3), translate (pan, -dist)
  const m=new Float32Array(16); for(let i=0;i<3;i++) for(let j=0;j<3;j++) m[4*j+i]=R[3*j+i];
  const t=[0,1,2].map(i=>-(R[i]*ctr[0]+R[3+i]*ctr[1]+R[6+i]*ctr[2])); m[12]=t[0]+pan[0]; m[13]=t[1]+pan[1]; m[14]=t[2]-dist; m[15]=1;
  const p=new Float32Array([f/asp,0,0,0, 0,f,0,0, 0,0,(far+near)/(near-far),-1, 0,0,2*far*near/(near-far),0]);
  const M=new Float32Array(16); for(let i=0;i<4;i++) for(let j=0;j<4;j++){ let s=0; for(let k=0;k<4;k++) s+=p[4*k+i]*m[4*j+k]; M[4*j+i]=s; }
  return {M, R:new Float32Array([R[0],R[1],R[2],R[3],R[4],R[5],R[6],R[7],R[8]])}; }
function attr(p,name,b){ const l=gl.getAttribLocation(p,name); if(l<0) return; gl.bindBuffer(gl.ARRAY_BUFFER,b); gl.enableVertexAttribArray(l); gl.vertexAttribPointer(l,3,gl.FLOAT,false,0,0); }
function resize(){ const r=window.devicePixelRatio||1, w=Math.round(cv.clientWidth*r), h=Math.round(cv.clientHeight*r); if(cv.width!==w||cv.height!==h){ cv.width=w; cv.height=h; } }
function draw(){ if(!gl||!owner) return; resize(); gl.viewport(0,0,cv.width,cv.height); gl.clearColor(1,1,1,1); gl.clear(gl.COLOR_BUFFER_BIT|gl.DEPTH_BUFFER_BIT); gl.enable(gl.DEPTH_TEST);
  const {M,R}=matrices(); gl.useProgram(P); attr(P,'p',buf.p); attr(P,'n',buf.n); attr(P,'c',buf.c);
  gl.uniformMatrix4fv(gl.getUniformLocation(P,'M'),false,M); gl.uniformMatrix3fv(gl.getUniformLocation(P,'R'),false,R);
  gl.uniform1f(gl.getUniformLocation(P,'flat_'),D.dim===2?1:0); gl.drawArrays(gl.TRIANGLES,0,nv);
  if(st.edges){ gl.useProgram(PE); attr(PE,'p',buf.e); gl.uniformMatrix4fv(gl.getUniformLocation(PE,'M'),false,M); gl.enable(gl.BLEND); gl.blendFunc(gl.SRC_ALPHA,gl.ONE_MINUS_SRC_ALPHA); gl.drawArrays(gl.LINES,0,ne_); gl.disable(gl.BLEND); } }
function pick(x,y){ if(!gl||!owner) return -1; const {M}=matrices(); gl.disable(gl.BLEND); gl.clearColor(0,0,0,1); gl.clear(gl.COLOR_BUFFER_BIT|gl.DEPTH_BUFFER_BIT);
  gl.useProgram(PK); attr(PK,'p',buf.p); attr(PK,'c',buf.k); gl.uniformMatrix4fv(gl.getUniformLocation(PK,'M'),false,M); gl.drawArrays(gl.TRIANGLES,0,nv);
  const px=new Uint8Array(4); gl.readPixels(x,y,1,1,gl.RGBA,gl.UNSIGNED_BYTE,px); draw(); return (px[0]|(px[1]<<8)|(px[2]<<16))-1; }
// ---- colour bar
function drawBar(){ const c=$('cbar'), g=c.getContext('2d'), w=c.width; g.clearRect(0,0,w,c.height); const f=F[st.field];
  $('bar_t').textContent=f? f.label : ''; if(!f) return;
  for(let i=0;i<w;i++){ const k=cmap(i/(w-1)); g.fillStyle=`rgb(${k[0]*255|0},${k[1]*255|0},${k[2]*255|0})`; g.fillRect(i,0,1,16); }
  g.fillStyle='#1d2433'; g.font='12px system-ui,sans-serif'; g.textBaseline='top'; g.fillText(fmt(st.cmin),0,22); const s=fmt(st.cmax); g.fillText(s,w-g.measureText(s).width,22);
  const mid=fmt((st.cmin+st.cmax)/2); g.fillText(mid,(w-g.measureText(mid).width)/2,22); }
// ---- mouse
let drag=null; cv.addEventListener('contextmenu',e=>e.preventDefault());
cv.addEventListener('mousedown',e=>{ drag={x:e.clientX,y:e.clientY,pan:e.button===2||e.shiftKey}; cv.style.cursor='grabbing'; });
window.addEventListener('mouseup',()=>{ drag=null; cv.style.cursor='grab'; });
window.addEventListener('mousemove',e=>{ if(drag){ const dx=e.clientX-drag.x, dy=e.clientY-drag.y; drag.x=e.clientX; drag.y=e.clientY;
    if(drag.pan||D.dim===2){ const s=dist*0.54/cv.clientHeight; pan[0]+=dx*s; pan[1]-=dy*s; }
    else { const a=Math.hypot(dx,dy); if(a>0) q=qmul(qaxis([dy/a,dx/a,0],a*0.01),q); }
    draw(); return; }
  const r=cv.getBoundingClientRect(); if(e.clientX<r.left||e.clientX>r.right||e.clientY<r.top||e.clientY>r.bottom){ $('tip').style.display='none'; return; }
  const k=window.devicePixelRatio||1, t=pick(Math.round((e.clientX-r.left)*k), Math.round((r.bottom-e.clientY)*k));
  const tip=$('tip'); if(t<0||t>=owner.length||!F[st.field]){ tip.style.display='none'; return; }
  const f=F[st.field], v=f.loc==='cell'? f.v[owner[t]] : (value(t,0)+value(t,1)+value(t,2))/3;
  tip.textContent=fmt(v)+(DENS?'   (density '+fmt(DENS[owner[t]])+')':''); tip.style.left=(e.clientX-r.left+14)+'px'; tip.style.top=(e.clientY-r.top+10)+'px'; tip.style.display='block'; });
cv.addEventListener('wheel',e=>{ e.preventDefault(); dist*=Math.exp(0.0012*e.deltaY); draw(); },{passive:false});
window.addEventListener('resize',draw);
$('png').onclick=()=>{ draw(); const a=document.createElement('a'); a.download='adaptosop_view.png'; a.href=cv.toDataURL('image/png'); a.click(); };
preset(D.dim===2?'z':'iso'); if(gl) rebuild();
window.adaptosopViewer={triangles:()=>owner?owner.length:0, state:st};
"""
