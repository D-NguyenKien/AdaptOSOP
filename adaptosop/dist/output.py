# Copyright (c) 2026 D. Nguyen Kien. Part of AdaptOSOP, released under the MIT License (see LICENSE).
"""Parallel VTK output of a distributed run: each rank writes its block of the grid as a
rectilinear-grid piece (``<name>_<rank>.vtr``, density as cell data, displacement as point
data) and rank 0 writes the ``<name>.pvtr`` file that ParaView opens. No rank gathers the field."""
from __future__ import annotations

import base64
import os

import numpy as np

from .grid import Grid


def _b64(a: np.ndarray) -> str:
    raw = np.ascontiguousarray(a).tobytes()
    return base64.b64encode(np.uint64(len(raw)).tobytes() + raw).decode("ascii")


def _extent(grid: Grid):
    """Node index extent of the rank's elements (6 numbers, z = 0 in 2D)."""
    ext = []
    for a, b in grid.erange:
        ext += [a, b]
    if grid.dim == 2:
        ext += [0, 0]
    return ext


def write(grid: Grid, outdir: str, density: np.ndarray, U=None, name: str = "design") -> str:
    """Write the pieces and the .pvtr file; returns the .pvtr path (on every rank)."""
    comm = grid.comm.tompi4py()
    rank = comm.Get_rank()
    piece_dir = os.path.join(outdir, name + "_pieces")
    if rank == 0:
        os.makedirs(piece_dir, exist_ok=True)
    comm.Barrier()
    ext = _extent(grid)
    coords = []
    for ax in range(3):
        if ax < grid.dim:
            a, b = grid.erange[ax]
            coords.append(np.arange(a, b + 1) * grid.h[ax])
        else:
            coords.append(np.zeros(1))
    pdata = ""
    if U is not None:
        Uloc = grid.da.createLocalVec()
        grid.da.globalToLocal(U, Uloc)
        ua = Uloc.getArray(readonly=True).reshape(-1, grid.dim)
        axes = [np.arange(a, b + 1) for a, b in grid.erange]
        g = np.meshgrid(*axes[::-1], indexing="ij")
        ijk = np.column_stack([t.ravel() for t in g[::-1]])
        u = ua[grid.local_node(ijk)]
        if grid.dim == 2:
            u = np.column_stack([u, np.zeros(len(u))])
        pdata = ('<PointData Vectors="displacement"><DataArray type="Float64" Name="displacement" '
                 f'NumberOfComponents="3" format="binary">{_b64(u.astype(np.float64))}</DataArray></PointData>')
        Uloc.destroy()
    piece = os.path.join(piece_dir, f"{name}_{rank}.vtr")
    es = " ".join(map(str, ext))
    with open(piece, "w") as f:
        f.write('<?xml version="1.0"?>\n<VTKFile type="RectilinearGrid" version="1.0" byte_order="LittleEndian" '
                'header_type="UInt64">\n')
        f.write(f'<RectilinearGrid WholeExtent="{es}"><Piece Extent="{es}">\n{pdata}\n')
        f.write('<CellData Scalars="density"><DataArray type="Float64" Name="density" format="binary">'
                f'{_b64(np.asarray(density, np.float64))}</DataArray></CellData>\n<Coordinates>\n')
        for c in coords:
            f.write(f'<DataArray type="Float64" format="binary">{_b64(c.astype(np.float64))}</DataArray>\n')
        f.write("</Coordinates></Piece></RectilinearGrid></VTKFile>\n")
    exts = comm.gather(ext, root=0)
    path = os.path.join(outdir, name + ".pvtr")
    if rank == 0:
        whole = [0, grid.nel[0], 0, grid.nel[1], 0, grid.nel[2] if grid.dim == 3 else 0]
        with open(path, "w") as f:
            f.write('<?xml version="1.0"?>\n<VTKFile type="PRectilinearGrid" version="1.0" byte_order="LittleEndian" '
                    'header_type="UInt64">\n')
            f.write(f'<PRectilinearGrid WholeExtent="{" ".join(map(str, whole))}" GhostLevel="0">\n')
            if U is not None:
                f.write('<PPointData Vectors="displacement"><PDataArray type="Float64" Name="displacement" '
                        'NumberOfComponents="3"/></PPointData>\n')
            f.write('<PCellData Scalars="density"><PDataArray type="Float64" Name="density"/></PCellData>\n')
            f.write('<PCoordinates><PDataArray type="Float64"/><PDataArray type="Float64"/>'
                    '<PDataArray type="Float64"/></PCoordinates>\n')
            for r, e in enumerate(exts):
                f.write(f'<Piece Extent="{" ".join(map(str, e))}" Source="{name}_pieces/{name}_{r}.vtr"/>\n')
            f.write("</PRectilinearGrid></VTKFile>\n")
    comm.Barrier()
    return path


def gather(grid: Grid, values: np.ndarray):
    """All element values on rank 0, in the global x-fastest element order (None elsewhere).
    Used only for the optional export of small enough designs."""
    comm = grid.comm.tompi4py()
    parts = comm.gather((grid.e_ijk, np.asarray(values)), root=0)
    if comm.Get_rank() != 0:
        return None
    nel = np.array(grid.nel)
    out = np.empty(grid.ne)
    for ijk, v in parts:
        idx = np.zeros(len(ijk), dtype=np.int64)
        stride = 1
        for ax in range(grid.dim):
            idx += ijk[:, ax] * stride
            stride *= nel[ax]
        out[idx] = v
    return out


def read(path: str):
    """Read a .pvtr file written by :func:`write` (one process): returns (element counts, cell
    densities in x-fastest order)."""
    import re
    base = os.path.dirname(os.path.abspath(path))
    text = open(path).read()
    whole = list(map(int, re.search(r'WholeExtent="([^"]+)"', text).group(1).split()))
    nel = [whole[1] - whole[0], whole[3] - whole[2], whole[5] - whole[4]]
    dim = 3 if nel[2] > 0 else 2
    nel = nel[:dim]
    out = np.empty(int(np.prod(nel)))
    for ext, src in re.findall(r'<Piece Extent="([^"]+)" Source="([^"]+)"', text):
        e = list(map(int, ext.split()))
        piece = open(os.path.join(base, src)).read()
        blob = re.search(r'Name="density" format="binary">([^<]+)<', piece).group(1)
        raw = base64.b64decode(blob)[8:]
        v = np.frombuffer(raw, dtype=np.float64)
        axes = [np.arange(e[2 * a], e[2 * a + 1]) for a in range(dim)]
        g = np.meshgrid(*axes[::-1], indexing="ij")
        ijk = np.column_stack([t.ravel() for t in g[::-1]])
        idx = np.zeros(len(ijk), dtype=np.int64)
        stride = 1
        for a in range(dim):
            idx += ijk[:, a] * stride
            stride *= nel[a]
        out[idx] = v
    return tuple(nel), out
