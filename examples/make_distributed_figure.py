# Copyright (c) 2026 D. Nguyen Kien. Part of AdaptOSOP, released under the MIT License (see LICENSE).
"""Figure of the distributed optimizer: the 2D MBB beam (mbb_distributed.json) and the 3D
cantilever (cantilever3d_distributed.json, STL export). Run the two examples first, e.g.

    mpiexec -n 2 adaptosop run examples/mbb_distributed.json -o results/mbb_distributed
    mpiexec -n 4 adaptosop run examples/cantilever3d_distributed.json -o results/cantilever3d_distributed
    python examples/make_distributed_figure.py results/mbb_distributed results/cantilever3d_distributed
"""
import json
import os
import sys

import matplotlib.pyplot as plt
import numpy as np
from mpl_toolkits.mplot3d.art3d import Poly3DCollection

from adaptosop.dist.output import read
from adaptosop.export import read_stl

OUT = os.path.join(os.path.dirname(__file__), "..", "docs", "figures", "distributed_designs.png")


def main(run2d, run3d, out=OUT):
    fig = plt.figure(figsize=(11, 3.6))
    ax = fig.add_axes([0.02, 0.12, 0.5, 0.72])
    nel, x = read(os.path.join(run2d, "design.pvtr"))
    r2 = json.load(open(os.path.join(run2d, "results.json")))["results"]
    ax.imshow(1 - x.reshape(nel[1], nel[0]), cmap="gray", origin="lower", vmin=0, vmax=1,
              extent=[0, 120, 0, 40], interpolation="nearest")
    ax.set_title(f"MBB beam, {nel[0]}x{nel[1]} grid, {r2['distributed']['ranks']} ranks", fontsize=10)
    ax.set_xticks([])
    ax.set_yticks([])
    ax3 = fig.add_axes([0.53, 0.0, 0.46, 1.0], projection="3d")
    V, F = read_stl(os.path.join(run3d, "design.stl"))
    r3 = json.load(open(os.path.join(run3d, "results.json")))["results"]
    tri = V[F]
    n = np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0])
    n /= np.linalg.norm(n, axis=1, keepdims=True) + 1e-30
    light = np.array([0.4, -0.6, 0.7])
    shade = 0.35 + 0.65 * np.clip(n @ (light / np.linalg.norm(light)), 0, 1)
    col = plt.cm.Blues(0.35 + 0.6 * shade)
    pc = Poly3DCollection(tri, facecolors=col, edgecolors=col, linewidths=0.3)
    ax3.add_collection3d(pc)
    lo, hi = V.min(axis=0), V.max(axis=0)
    ax3.set_xlim(lo[0], hi[0])
    ax3.set_ylim(lo[1], hi[1])
    ax3.set_zlim(lo[2], hi[2])
    ax3.set_box_aspect(hi - lo)
    ax3.view_init(elev=18, azim=-55)
    ax3.set_axis_off()
    g = r3["distributed"]["grid"]
    ax3.set_title(f"3D cantilever, {g[0]}x{g[1]}x{g[2]} grid, {r3['distributed']['ranks']} ranks", fontsize=10, y=0.93)
    fig.savefig(out, dpi=150)
    print("wrote", out)


if __name__ == "__main__":
    main(*sys.argv[1:3])
