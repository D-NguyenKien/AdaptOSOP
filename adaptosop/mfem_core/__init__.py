# Copyright (c) 2026 D. Nguyen Kien. Part of AdaptOSOP, released under the MIT License (see LICENSE).
"""MFEM as an FEM core for AdaptOSOP (ROADMAP item 9).

MFEM (BSD-3-Clause, https://mfem.org) assembles and solves in parallel on unstructured meshes
that are partitioned over the MPI ranks. AdaptOSOP keeps the geometry, meshing, project files,
optimizer and output; this package hands the mesh to MFEM and runs distributed topology
optimization on it:

* :mod:`.mesh`: an AdaptOSOP mesh with its boundary groups and regions as an MFEM mesh
  (attributes), partitioned and optionally refined in parallel;
* :mod:`.elasticity`: the linear elastic analysis (H1 elements of order 1 or 2, PCG with hypre
  BoomerAMG) with element-wise stiffness factors;
* :mod:`.filter`: the Helmholtz PDE density filter (Lazarov and Sigmund 2011), which needs no
  neighbour search across ranks;
* :mod:`.topopt`: minimum compliance with a volume constraint, MMA with global sums;
* :mod:`.project`: project files with ``"distributed": {"backend": "mfem"}``.

It uses PyMFEM's parallel build (``pip install mfem mfem-mpich``), which brings MPICH and its
own mpi4py; install it in a separate virtual environment from petsc4py built with Open MPI.
"""


def available() -> bool:
    """Whether PyMFEM's parallel module can be imported."""
    try:
        import mfem.par  # noqa: F401
    except Exception:  # noqa: BLE001 - not installed or a broken MPI
        return False
    return True
