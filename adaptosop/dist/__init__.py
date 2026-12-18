# Copyright (c) 2026 D. Nguyen Kien. Part of AdaptOSOP, released under the MIT License (see LICENSE).
"""Fully distributed topology optimization on structured grids (PETSc and MPI).

Every MPI rank holds only its block of the grid: its nodes, elements, densities, filter rows,
part of the stiffness matrix and its share of the MMA update. No rank holds the whole model,
so the model size grows with the number of ranks. The design follows TopOpt_in_PETSc
(Aage, Andreassen and Lazarov 2015):

* :mod:`.grid`: the structured grid (a PETSc DMDA), the element ownership, supports and loads;
* :mod:`.solver`: assembly of the distributed stiffness matrix and CG with geometric multigrid;
* :mod:`.filter`: the density filter as a distributed matrix;
* :mod:`.topopt`: the optimization loop (SIMP, compliance with a volume constraint, MMA with
  global reductions);
* :mod:`.output`: parallel VTK output (one piece per rank);
* :mod:`.project`: the project-file entry point (``"optimization": {"distributed": true}``).
"""
